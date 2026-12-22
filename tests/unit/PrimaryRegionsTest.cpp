#include "TestUtils.hpp"

#include <algorithm>
#include <cctype>
#include <set>
#include <string>

using test::Index3;
using test::makeBox;
using test::primaryInvariants;
using test::quadSide;

namespace
{

/// Cuts once along each axis through `seed`.
void cutXYZ(VoxelMeshCutter& cutter, VoxelId seed)
{
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
        cutter.cut(seed, a);
}

} // namespace

TEST(PrimaryRegions, BoxEdgeTable)
{
    std::set<std::pair<int, int>> edges;
    for (int k = 0; k < 12; ++k)
    {
        const int a = VoxelMeshCutter::boxEdgeAxis(k);
        const int c = VoxelMeshCutter::boxEdgeCorner(k);
        EXPECT_EQ((c >> a) & 1, 0);
        edges.insert({c, c | (1 << a)});
    }
    EXPECT_EQ(edges.size(), 12u);
}

TEST(PrimaryRegions, NoneBeforeCuts)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    cutter.computePrimaryRegions();
    EXPECT_TRUE(cutter.primaryRegions().empty());
    EXPECT_TRUE(cutter.primaryEdges().empty());
    // Every dual region still gets a node.
    EXPECT_NO_THROW(cutter.node(cutter.dualRoot()));
}

TEST(PrimaryRegions, OneBoxIsTheWholeMesh)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(1, 1, 1));
    cutter.computePrimaryRegions();
    ASSERT_EQ(cutter.primaryRegions().size(), 1u);
    const auto& p = cutter.primaryRegions()[0];
    EXPECT_EQ(p.region->size(), 64u);
    // Nodes at the mesh corners, in box corner order.
    for (int c = 0; c < 8; ++c)
        EXPECT_TRUE((cutter.node(*p.duals[static_cast<std::size_t>(c)]) ==
                     Index3((c & 1) * 4, ((c >> 1) & 1) * 4, ((c >> 2) & 1) * 4))
                        .all())
            << "corner " << c;
    // 12 straight edges along the mesh's edges.
    ASSERT_EQ(cutter.primaryEdges().size(), 12u);
    for (const auto& e : cutter.primaryEdges())
    {
        EXPECT_EQ(e.path.size(), 5u);
        EXPECT_EQ(e.primaries.size(), 1u);
    }
    EXPECT_TRUE(primaryInvariants(cutter));
}

TEST(PrimaryRegions, MiddleSlabIsSplitAtItsMiddle)
{
    const VoxelMesh mesh = makeBox(6, 2, 2);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(1, 0, 0), Axis::X); // slabs x: [0, 2) [2, 4) [4, 6)
    cutter.cut(mesh.id(3, 0, 0), Axis::X);
    cutter.cut(mesh.id(0, 0, 0), Axis::Y);
    cutter.cut(mesh.id(0, 0, 0), Axis::Z);
    ASSERT_EQ(cutter.dualRegions().size(), 12u);
    cutter.computePrimaryRegions();

    const auto& primaries = cutter.primaryRegions();
    ASSERT_EQ(primaries.size(), 2u);
    EXPECT_EQ(primaries[0].region->size(), 12u);
    EXPECT_EQ(primaries[1].region->size(), 12u);
    for (MeshRegion* d : cutter.dualRegions())
    {
        const auto x = mesh.position(d->voxels()[0])[0];
        EXPECT_EQ(cutter.node(*d)[0], x < 2 ? 0 : x < 4 ? 3 : 6);
    }
    const auto field = cutter.primaryRegionField();
    EXPECT_EQ(field(2, 0, 0), field(0, 0, 0));
    EXPECT_EQ(field(3, 0, 0), field(5, 0, 0));
    EXPECT_NE(field(2, 0, 0), field(3, 0, 0));
    EXPECT_TRUE(primaryInvariants(cutter));
}

TEST(PrimaryRegions, TwoByTwoByTwo)
{
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
    {
        cutter.cut(mesh.id(1, 1, 1), a);
        cutter.cut(mesh.id(3, 3, 3), a);
    }
    ASSERT_EQ(cutter.dualRegions().size(), 27u);
    cutter.computePrimaryRegions();
    ASSERT_EQ(cutter.primaryRegions().size(), 8u);
    ASSERT_EQ(cutter.primaryEdges().size(), 54u);

    int shared[5] = {};
    for (const auto& e : cutter.primaryEdges())
        ++shared[e.primaries.size()];
    EXPECT_EQ(shared[1], 24);
    EXPECT_EQ(shared[2], 24);
    EXPECT_EQ(shared[4], 6);

    // Inner edges run where their 4 primary regions meet: the central lines.
    for (const auto& e : cutter.primaryEdges())
        if (e.primaries.size() == 4)
            for (const auto c : e.path)
            {
                const Index3 p = mesh.cornerFromIndex(c);
                const int a = static_cast<int>(e.axis);
                EXPECT_EQ(p[(a + 1) % 3], 3);
                EXPECT_EQ(p[(a + 2) % 3], 3);
            }
    // Every path leaves its low node along +axis and enters its high node
    // along +axis.
    for (const auto& e : cutter.primaryEdges())
    {
        ASSERT_GE(e.path.size(), 2u);
        Index3 step = Index3::Zero();
        step[static_cast<int>(e.axis)] = 1;
        EXPECT_TRUE((mesh.cornerFromIndex(e.path[1]) - mesh.cornerFromIndex(e.path[0]) == step).all());
        EXPECT_TRUE((mesh.cornerFromIndex(e.path.back()) - mesh.cornerFromIndex(e.path[e.path.size() - 2]) == step).all());
    }
    for (const auto& p : cutter.primaryRegions())
        EXPECT_EQ(p.region->size(), 27u);
    EXPECT_TRUE(primaryInvariants(cutter));
}

TEST(PrimaryRegions, SidesOfBoxesFollowNormals)
{
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
    {
        cutter.cut(mesh.id(1, 1, 1), a);
        cutter.cut(mesh.id(3, 3, 3), a);
    }
    cutter.computePrimaryRegions();
    for (const auto& p : cutter.primaryRegions())
    {
        const auto& skin = p.region->boundaries();
        for (std::size_t q = 0; q < skin.cellCount(); ++q)
            EXPECT_EQ(p.skinFaces[q], quadSide(skin, static_cast<QuadMesh::CellId>(q)));
    }
}

TEST(PrimaryRegions, SidesComeFromEdgesNotNormals)
{
    // A bump on the top face: its sides face X / Y but belong to side Z+.
    VoxelMesh mesh(4, 4, 5);
    for (int k = 0; k < 4; ++k)
        for (int j = 0; j < 4; ++j)
            for (int i = 0; i < 4; ++i)
                mesh.addVoxel(i, j, k);
    mesh.addVoxel(1, 2, 4);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(1, 1, 1));
    cutter.computePrimaryRegions();
    ASSERT_EQ(cutter.primaryRegions().size(), 1u);

    const auto& p = cutter.primaryRegions()[0];
    const auto& skin = p.region->boundaries();
    int bump = 0;
    for (std::size_t q = 0; q < skin.cellCount(); ++q)
    {
        double z = 0;
        for (const auto v : skin.cell(static_cast<QuadMesh::CellId>(q)))
            z += skin.point(v)[2] / 4;
        if (z > 4.0 + 1e-9)
        {
            ++bump;
            EXPECT_EQ(p.skinFaces[q], VoxelMeshCutter::ZPlus);
        }
    }
    EXPECT_EQ(bump, 5);
    for (int c = 0; c < 8; ++c)
        EXPECT_EQ(cutter.node(*p.duals[static_cast<std::size_t>(c)])[2], ((c >> 2) & 1) * 4);
    EXPECT_TRUE(primaryInvariants(cutter));
}

TEST(PrimaryRegions, NoBoxWhenAnOctantIsMissing)
{
    VoxelMesh mesh = makeBox(4, 4, 4);
    for (int k = 2; k < 4; ++k)
        for (int j = 2; j < 4; ++j)
            for (int i = 2; i < 4; ++i)
                mesh.removeVoxel(i, j, k);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(1, 1, 1));
    EXPECT_EQ(cutter.dualRegions().size(), 7u);
    cutter.computePrimaryRegions();
    EXPECT_TRUE(cutter.primaryRegions().empty());
}

TEST(PrimaryRegions, EachCutUpdatesThem)
{
    const VoxelMesh mesh = makeBox(6, 2, 2);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(1, 0, 0), Axis::X);
    cutter.cut(mesh.id(1, 0, 0), Axis::Y);
    EXPECT_TRUE(cutter.primaryRegions().empty()); // no box yet
    EXPECT_TRUE(cutter.primaryRegionError().empty());

    cutter.cut(mesh.id(1, 0, 0), Axis::Z); // closes the first box
    ASSERT_EQ(cutter.primaryRegions().size(), 1u);
    EXPECT_TRUE(primaryInvariants(cutter));
    for (MeshRegion* d : cutter.dualRegions())
        EXPECT_TRUE((cutter.node(*d) == cutter.dualInfo(*d).node).all());

    cutter.cut(mesh.id(3, 0, 0), Axis::X); // a second box along X
    EXPECT_TRUE(cutter.primaryRegionError().empty());
    EXPECT_EQ(cutter.primaryRegions().size(), 2u);
    EXPECT_TRUE(primaryInvariants(cutter));
    for (MeshRegion* d : cutter.dualRegions())
        EXPECT_TRUE((cutter.node(*d) == cutter.dualInfo(*d).node).all());
}

TEST(PrimaryRegions, NodeMatchesDualInfo)
{
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(2, 2, 2));
    cutter.computePrimaryRegions();
    for (MeshRegion* d : cutter.dualRegions())
        EXPECT_TRUE((cutter.node(*d) == cutter.dualInfo(*d).node).all());
}

TEST(PrimaryRegions, TargetIsTheMiddleOfTheZone)
{
    // Two boxes along X: the 4 regions of each slab are an X-zone. The middle
    // ones are in a box on each side, so their candidates must touch both:
    // x = 3 only.
    const VoxelMesh mesh = makeBox(6, 2, 2);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(1, 0, 0));
    cutter.cut(mesh.id(3, 0, 0), Axis::X);
    cutter.computePrimaryRegions();
    ASSERT_EQ(cutter.primaryRegions().size(), 2u);
    for (const auto& info : cutter.dualInfos())
    {
        EXPECT_DOUBLE_EQ(info.target[1], info.lo[1] == 0 && info.hi[1] == 1 ? 0.0 : 2.0);
        if (info.hi[0] == 2)
            EXPECT_DOUBLE_EQ(info.target[0], 0.0);
        if (info.lo[0] == 2)
            EXPECT_DOUBLE_EQ(info.target[0], 3.0);
        if (info.lo[0] == 4)
            EXPECT_DOUBLE_EQ(info.target[0], 6.0);
    }
    EXPECT_TRUE(primaryInvariants(cutter));
}

TEST(PrimaryRegions, CoordinatesFollowAdjacency)
{
    // Two cuts per axis: a 2 x 2 x 2 grid of primary regions.
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
    {
        cutter.cut(mesh.id(1, 1, 1), a);
        cutter.cut(mesh.id(3, 3, 3), a);
    }
    ASSERT_EQ(cutter.primaryRegions().size(), 8u);
    const auto coords = cutter.primaryRegionCoordinates();
    ASSERT_EQ(coords.size(), 8u);

    // Which half of the box (0 low, 1 high) each region is in, per axis.
    auto half = [&](std::size_t p) {
        Index3 lo = Index3::Constant(100);
        for (const VoxelId v : cutter.primaryRegions()[p].region->voxels())
            lo = lo.min(mesh.position(v));
        return (lo > 0).cast<VoxelMesh::Index>().eval();
    };
    // Coordinates are positions, up to the root's offset.
    const Index3 offset = coords[0] - half(0);
    std::set<std::array<long, 3>> seen;
    for (std::size_t p = 0; p < 8; ++p)
    {
        EXPECT_TRUE((coords[p] - offset == half(p)).all()) << "region " << p;
        seen.insert({static_cast<long>(coords[p][0]), static_cast<long>(coords[p][1]),
                     static_cast<long>(coords[p][2])});
    }
    EXPECT_EQ(seen.size(), 8u);
    // The first group starts at x = 0.
    VoxelMesh::Index minX = 100;
    for (const Index3& c : coords)
        minX = std::min(minX, c[0]);
    EXPECT_EQ(minX, 0);
}

TEST(PrimaryRegions, SingleRegionAtOrigin)
{
    const VoxelMesh mesh = makeBox(6, 2, 2);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(1, 0, 0));
    ASSERT_EQ(cutter.primaryRegions().size(), 1u);
    const auto coords = cutter.primaryRegionCoordinates();
    ASSERT_EQ(coords.size(), 1u);
    EXPECT_TRUE((coords[0] == Index3::Zero()).all());
}

namespace
{

/// A 6 x 6 x 6 box missing its high octant (x, y, z >= 3).
VoxelMesh boxWithoutCorner()
{
    VoxelMesh mesh(6, 6, 6);
    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 6; ++j)
            for (int i = 0; i < 6; ++i)
                if (i < 3 || j < 3 || k < 3)
                    mesh.addVoxel(i, j, k);
    return mesh;
}

/// A 6 x 6 x 6 box with a 2 x 2 x 2 bump on top of its low corner
/// (x, y < 2, z in [6, 8)).
VoxelMesh boxWithBump()
{
    VoxelMesh mesh(6, 6, 8);
    for (int k = 0; k < 8; ++k)
        for (int j = 0; j < 6; ++j)
            for (int i = 0; i < 6; ++i)
                if (k < 6 || (i < 2 && j < 2))
                    mesh.addVoxel(i, j, k);
    return mesh;
}

} // namespace

TEST(PrimaryRegions, CornerRegionsOfOneBoxAreClaimedWhole)
{
    // Each of the 8 dual regions is a corner of the only box, with a side
    // missing along every axis: the box takes it whole, wherever its node is
    // (the bump's region included).
    const VoxelMesh mesh = boxWithBump();
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(2, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    ASSERT_EQ(cutter.primaryRegions().size(), 1u);
    EXPECT_EQ(cutter.unclaimedVoxelCount(), 0u);
    const auto claimed = cutter.claimedPrimaryRegionField();
    for (VoxelId id = 0; id < mesh.voxelCount(); ++id)
        EXPECT_EQ(claimed(mesh.position(id)), 0) << "voxel " << id;
}

TEST(ValidCuts, FirstCutNeedsAllThreeAxes)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    EXPECT_FALSE(cutter.dualStructureError().empty()); // no box yet

    // One cut alone closes no box: undone, and an all-capitals error.
    try
    {
        cutter.cutValid(mesh.id(1, 1, 1), Axis::X);
        ADD_FAILURE() << "no NoPrimaryRegionError";
    }
    catch (const NoPrimaryRegionError& e)
    {
        const std::string message = e.what();
        EXPECT_TRUE(std::none_of(message.begin(), message.end(),
                                 [](unsigned char c) { return std::islower(c); }))
            << message;
    }
    EXPECT_EQ(cutter.cutCount(), 0);
    EXPECT_EQ(cutter.dualRegions().size(), 1u);
    EXPECT_TRUE(cutter.cuts().empty());
    EXPECT_EQ(cutter.cutFaces(mesh.id(1, 1, 1)), 0);
    EXPECT_EQ(cutter.visibility(mesh.id(1, 1, 1)), 0);
    EXPECT_TRUE(test::dualInvariants(cutter));

    // The three together are valid.
    const VoxelId v = mesh.id(1, 1, 1);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    EXPECT_EQ(cutter.cutCount(), 3);
    EXPECT_EQ(cutter.primaryRegions().size(), 1u);
    EXPECT_TRUE(cutter.dualStructureError().empty());
    EXPECT_EQ(cutter.unclaimedVoxelCount(), 0u);
}

TEST(ValidCuts, CutAddingNoBoxIsKept)
{
    const VoxelMesh mesh = boxWithoutCorner();
    VoxelMeshCutter cutter(mesh);
    // Like B6: the Y and Z planes of the first cut (between layers 2 and 3)
    // run along the missing octant's sides; the X plane does not.
    const VoxelId v = mesh.id(1, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    ASSERT_EQ(cutter.primaryRegions().size(), 1u);

    // An X cut at x = 4: the slab beyond it has no voxel where y, z >= 3, so
    // its 3 dual regions close no box. Primary regions can still be built
    // (their voxels are flooded into the existing box), so the cut is kept.
    EXPECT_NO_THROW(cutter.cutValid(mesh.id(4, 0, 0), Axis::X));
    EXPECT_EQ(cutter.cutCount(), 4);
    EXPECT_EQ(cutter.primaryRegions().size(), 1u);
    EXPECT_GT(cutter.unclaimedVoxelCount(), 0u);
    EXPECT_TRUE(test::dualInvariants(cutter));
}

TEST(PrimaryRegions, CornerOfNoBoxIsFlooded)
{
    const VoxelMesh mesh = boxWithoutCorner();
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(1, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});

    // The same X cut without validation: its 3 dual regions are claimed by
    // no box but flooded into the neighbouring one.
    cutter.cut(mesh.id(4, 0, 0), Axis::X);

    EXPECT_GT(cutter.unclaimedVoxelCount(), 0u);
    ASSERT_EQ(cutter.primaryRegions().size(), 1u);
    EXPECT_TRUE(cutter.dualStructureError().empty());
    const auto field = cutter.primaryRegionField();
    for (VoxelId id = 0; id < mesh.voxelCount(); ++id)
        EXPECT_EQ(field(mesh.position(id)), 0) << "voxel " << id;
    EXPECT_TRUE(test::dualInvariants(cutter));
    EXPECT_TRUE(primaryInvariants(cutter));
}

TEST(ValidCuts, ValidCutIsKept)
{
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(1, 1, 1);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    cutter.cutValid(mesh.id(3, 3, 3), Axis::X);
    EXPECT_EQ(cutter.cutCount(), 4);
    EXPECT_EQ(cutter.primaryRegions().size(), 2u);
    EXPECT_TRUE(cutter.dualStructureError().empty());
    EXPECT_TRUE(primaryInvariants(cutter));
}

TEST(ValidCuts, FailedCutInsideATransactionUndoesTheEarlierOnes)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(1, 1, 1);
    // The last cut is on the top layer: no link to cut.
    EXPECT_THROW(cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {mesh.id(1, 1, 3), Axis::Z}}),
                 CutError);
    EXPECT_EQ(cutter.cutCount(), 0);
    EXPECT_EQ(cutter.dualRegions().size(), 1u);
    EXPECT_TRUE(test::dualInvariants(cutter));
}
