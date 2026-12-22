#include "TestUtils.hpp"

using test::dualInvariants;
using test::Index3;
using test::makeBox;

TEST(VoxelMeshCutter, StartsWithOneDualRegion)
{
    const VoxelMesh mesh = makeBox(3, 3, 3);
    VoxelMeshCutter cutter(mesh);
    EXPECT_EQ(&cutter.mesh(), &mesh);
    ASSERT_EQ(cutter.dualRegions().size(), 1u);
    EXPECT_EQ(cutter.dualRegions()[0], &cutter.dualRoot());
    EXPECT_EQ(cutter.dualRoot().size(), 27u);
    EXPECT_TRUE(cutter.dualNeighbours(cutter.dualRoot()).empty());
    EXPECT_EQ(cutter.cutCount(), 0);
    EXPECT_TRUE(cutter.cuts().empty());
    EXPECT_TRUE(dualInvariants(cutter));
}

TEST(VoxelMeshCutter, CutSplitsBetweenLayers)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(1, 1, 1), Axis::Z);

    const auto duals = cutter.dualRegions();
    ASSERT_EQ(duals.size(), 2u);
    EXPECT_EQ(duals[0]->size(), 32u);
    EXPECT_EQ(duals[1]->size(), 32u);
    // The seed's layer stays on the - side.
    EXPECT_EQ(&cutter.dualRegionOf(mesh.id(0, 0, 1)), duals[0]);
    EXPECT_EQ(&cutter.dualRegionOf(mesh.id(0, 0, 2)), duals[1]);
    EXPECT_FALSE(cutter.isLinked(mesh.id(0, 0, 1), Axis::Z, +1));
    EXPECT_FALSE(cutter.isLinked(mesh.id(0, 0, 2), Axis::Z, -1));
    EXPECT_TRUE(cutter.isLinked(mesh.id(0, 0, 0), Axis::Z, +1));
    EXPECT_TRUE(cutter.dualNeighbours(*duals[0]).count(duals[1]));
    EXPECT_EQ(cutter.dualRoot().childCount(), 2u);
    EXPECT_TRUE(dualInvariants(cutter));
}

TEST(VoxelMeshCutter, CutCrossesExistingRegions)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(1, 1, 1), Axis::Z);
    cutter.cut(mesh.id(0, 3, 3), Axis::X); // the plane x = 0 crosses both regions
    const auto duals = cutter.dualRegions();
    ASSERT_EQ(duals.size(), 4u);
    for (MeshRegion* d : duals)
    {
        EXPECT_TRUE(d->size() == 8u || d->size() == 24u);
        EXPECT_EQ(cutter.dualNeighbours(*d).size(), 2u);
    }
    EXPECT_TRUE(dualInvariants(cutter));
}

TEST(VoxelMeshCutter, CutFacesAreQuadsGroupedByCut)
{
    const VoxelMesh mesh = makeBox(8, 4, 4);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(3, 1, 1), Axis::X);
    cutter.cut(mesh.id(3, 1, 1), Axis::Y);
    cutter.cut(mesh.id(3, 1, 1), Axis::Z);
    const QuadMesh& cuts = cutter.cuts();
    EXPECT_EQ(cuts.cellCount(), 16u + 32u + 32u);
    EXPECT_EQ(cuts.pointCount(), 97u); // shared points
    int perCut[3] = {};
    for (std::size_t q = 0; q < cuts.cellCount(); ++q)
    {
        const int g = cuts.group(static_cast<QuadMesh::CellId>(q));
        ++perCut[g];
        EXPECT_EQ(test::quadSide(cuts, static_cast<QuadMesh::CellId>(q)),
                  2 * static_cast<int>(cutter.cutAxis(g)) + 1); // normals along +axis
    }
    EXPECT_EQ(perCut[0], 16);
    EXPECT_EQ(perCut[1], 32);
    EXPECT_EQ(perCut[2], 32);
    EXPECT_EQ(cutter.cutAxis(1), Axis::Y);
    EXPECT_EQ(cutter.dualRegions().size(), 8u);
    EXPECT_TRUE(dualInvariants(cutter));
}

TEST(VoxelMeshCutter, CutFacesBits)
{
    const VoxelMesh mesh = makeBox(2, 1, 1);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(0, 0, 0), Axis::X);
    EXPECT_EQ(cutter.cutFaces(mesh.id(0, 0, 0)), 1 << 1); // X+
    EXPECT_EQ(cutter.cutFaces(mesh.id(1, 0, 0)), 1 << 0); // X-
}

TEST(VoxelMeshCutter, InvalidInputThrows)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    VoxelMeshCutter cutter(mesh);
    EXPECT_THROW(cutter.cut(99, Axis::X), std::invalid_argument);
    EXPECT_THROW(cutter.cut(EMPTY_VOXEL, Axis::X), std::invalid_argument);
    EXPECT_THROW(cutter.cut(0, static_cast<Axis>(5)), std::invalid_argument);
    EXPECT_EQ(cutter.cutCount(), 0);
}

TEST(VoxelMeshCutter, CutOnBoundaryOrTwiceThrowsAndChangesNothing)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    EXPECT_THROW(cutter.cut(mesh.id(0, 0, 3), Axis::Z), CutError); // top layer
    cutter.cut(mesh.id(1, 1, 1), Axis::Z);
    EXPECT_THROW(cutter.cut(mesh.id(3, 3, 1), Axis::Z), CutError); // same plane
    EXPECT_EQ(cutter.cutCount(), 1);
    EXPECT_EQ(cutter.dualRegions().size(), 2u);
    EXPECT_TRUE(dualInvariants(cutter));
}

TEST(VoxelMeshCutter, CutNotSeparatingRegionThrowsAndChangesNothing)
{
    // A ring in the XZ plane: a Z cut through one side leaves it connected
    // through the other side.
    VoxelMesh mesh(3, 1, 3);
    for (int k = 0; k < 3; ++k)
        for (int i = 0; i < 3; ++i)
            if (i != 1 || k != 1)
                mesh.addVoxel(i, 0, k);
    VoxelMeshCutter cutter(mesh);
    EXPECT_THROW(cutter.cut(mesh.id(0, 0, 1), Axis::Z), CutError);
    EXPECT_EQ(cutter.dualRegions().size(), 1u);
    EXPECT_TRUE(cutter.isLinked(mesh.id(0, 0, 1), Axis::Z, +1));
    EXPECT_TRUE(cutter.cuts().empty());
    EXPECT_TRUE(dualInvariants(cutter));

    // A full-width cut separates it.
    cutter.cut(mesh.id(0, 0, 0), Axis::Z);
    const auto duals = cutter.dualRegions();
    ASSERT_EQ(duals.size(), 2u);
    EXPECT_EQ(duals[0]->size(), 3u);
    EXPECT_EQ(duals[1]->size(), 5u);
    EXPECT_TRUE(dualInvariants(cutter));
}

TEST(VoxelMeshCutter, DualRegionField)
{
    VoxelMesh mesh = makeBox(2, 1, 2);
    mesh.removeVoxel(1, 0, 1);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(0, 0, 0), Axis::Z);
    const auto field = cutter.dualRegionField();
    EXPECT_EQ(field(0, 0, 0), 0);
    EXPECT_EQ(field(1, 0, 0), 0);
    EXPECT_EQ(field(0, 0, 1), 1);
    EXPECT_EQ(field(1, 0, 1), -1); // empty cell
}

TEST(VoxelMeshCutter, DualInfo)
{
    const VoxelMesh mesh = makeBox(6, 2, 2);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(1, 0, 0), Axis::X);
    cutter.cut(mesh.id(3, 0, 0), Axis::X);
    const auto duals = cutter.dualRegions();
    ASSERT_EQ(duals.size(), 3u);
    const auto middle = cutter.dualInfo(*duals[1]); // x in [2, 4)
    EXPECT_TRUE((middle.lo == Index3(2, 0, 0)).all());
    EXPECT_TRUE((middle.hi == Index3(4, 2, 2)).all());
    EXPECT_TRUE((middle.middle == Index3(3, 1, 1)).all());
    EXPECT_EQ(middle.parents[0].size(), 1u);
    EXPECT_EQ(middle.children[0].size(), 1u);
    EXPECT_TRUE(middle.parents[1].empty());
    // No box: O(c) is all empty, so the candidates are the corners with the
    // fewest voxels around, on the 4 long edges of the mesh at x = 2, 3 and
    // 4. Of equal intervals, the one nearest the middle of the box: x = 3.
    EXPECT_DOUBLE_EQ(middle.target[0], 3.0);
    EXPECT_EQ(middle.node[0], 3);
    EXPECT_TRUE(middle.node[1] == 0 || middle.node[1] == 2);
    EXPECT_TRUE(middle.node[2] == 0 || middle.node[2] == 2);
    EXPECT_THROW(cutter.dualInfo(cutter.dualRoot()), std::invalid_argument);
}

TEST(VoxelMeshCutter, DualNeighboursOfNonLeafThrows)
{
    const VoxelMesh mesh = makeBox(2, 1, 1);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(0, Axis::X);
    EXPECT_THROW(cutter.dualNeighbours(cutter.dualRoot()), std::invalid_argument);
}

TEST(VoxelMeshCutter, VisibilityFollowsCutSurfaces)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    {
        EXPECT_EQ(cutter.visibility(v), 0);
        for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
            EXPECT_FALSE(cutter.canCut(v, a));
    }

    // A full box: the Z surface spans the layer, and expanding along Z covers
    // every voxel.
    cutter.cut(mesh.id(1, 1, 1), Axis::Z);
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
        EXPECT_EQ(cutter.visibility(v), 4);
    EXPECT_FALSE(cutter.canCut(mesh.id(0, 0, 0), Axis::X)); // needs Y too
    cutter.cut(mesh.id(1, 1, 1), Axis::Y);
    EXPECT_TRUE(cutter.canCut(mesh.id(0, 0, 0), Axis::X));
    EXPECT_FALSE(cutter.canCut(mesh.id(0, 0, 0), Axis::Y)); // needs X
    EXPECT_FALSE(cutter.canCut(mesh.id(0, 0, 0), Axis::Z));
    EXPECT_THROW(cutter.canCut(EMPTY_VOXEL, Axis::X), std::invalid_argument);

    // Visible along X and Y now; Z cuts also need a linked +Z neighbour, and
    // their plane more than 1 voxel away from the Z cut at z = 2.
    cutter.cut(mesh.id(1, 1, 1), Axis::X);
    EXPECT_FALSE(cutter.canCut(mesh.id(1, 1, 0), Axis::Z)); // plane z = 1: too close
    EXPECT_FALSE(cutter.canCut(mesh.id(1, 1, 2), Axis::Z)); // plane z = 3: too close
    EXPECT_FALSE(cutter.canCut(mesh.id(1, 1, 3), Axis::Z)); // top layer: no +Z neighbour
    EXPECT_FALSE(cutter.canCut(mesh.id(1, 1, 1), Axis::Z)); // link already cut
    EXPECT_FALSE(cutter.canCut(mesh.id(3, 0, 0), Axis::X)); // last column along X
}

TEST(VoxelMeshCutter, CutsWithTheSameNormalAreMoreThanOneVoxelApart)
{
    const VoxelMesh mesh = makeBox(4, 4, 6);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(1, 1, 1), Axis::Z); // plane z = 2
    cutter.cut(mesh.id(1, 1, 1), Axis::Y);
    cutter.cut(mesh.id(1, 1, 1), Axis::X);
    EXPECT_EQ(cutter.cutPlane(0), 2);
    EXPECT_FALSE(cutter.canCut(mesh.id(1, 1, 2), Axis::Z)); // plane 3: distance 1
    EXPECT_TRUE(cutter.canCut(mesh.id(1, 1, 3), Axis::Z));  // plane 4: distance 2
    EXPECT_TRUE(cutter.canCut(mesh.id(1, 1, 4), Axis::Z));  // plane 5
}

TEST(VoxelMeshCutter, CutsThatDoNotOverlapCanShareAPlane)
{
    // A U: a base 2 voxels high and two pillars, x in [0, 2] and [5, 7].
    VoxelMesh mesh(8, 3, 6);
    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 8; ++i)
                if (k < 2 || i < 3 || i > 4)
                    mesh.addVoxel(i, j, k);
    VoxelMeshCutter cutter(mesh);
    cutter.cut(mesh.id(1, 1, 3), Axis::Z); // left pillar, plane z = 4
    cutter.cut(mesh.id(1, 0, 0), Axis::Y);
    cutter.cut(mesh.id(5, 1, 3), Axis::X);
    EXPECT_EQ(cutter.cutRefusal(mesh.id(6, 1, 3), Axis::Z), ""); // same plane
    EXPECT_EQ(cutter.cutRefusal(mesh.id(6, 1, 2), Axis::Z), ""); // plane z = 3
}

TEST(VoxelMeshCutter, VisibilityStopsAtEmptyCells)
{
    // An L in the XZ plane: a bottom bar along X and a column at x = 0.
    VoxelMesh mesh(3, 2, 3);
    for (int i = 0; i < 3; ++i)
        mesh.addVoxel(i, 0, 0);
    mesh.addVoxel(0, 0, 1);
    mesh.addVoxel(0, 0, 2);
    // And (2, 0, 2), above a gap at (2, 0, 1), reached through y = 1.
    for (int k = 0; k < 3; ++k)
        mesh.addVoxel(2, 1, k);
    mesh.addVoxel(2, 0, 2);
    VoxelMeshCutter cutter(mesh);

    // The X cut at x = 1 floods only (1, 0, 0) (the plane x = 1 holds no
    // other voxel), and its expansion along X walks to x = 0 and x = 2.
    cutter.cut(mesh.id(1, 0, 0), Axis::X);
    EXPECT_TRUE(cutter.isVisible(mesh.id(0, 0, 0), Axis::X));
    EXPECT_TRUE(cutter.isVisible(mesh.id(1, 0, 0), Axis::X));
    EXPECT_TRUE(cutter.isVisible(mesh.id(2, 0, 0), Axis::X));
    EXPECT_FALSE(cutter.isVisible(mesh.id(0, 0, 1), Axis::X));
    EXPECT_FALSE(cutter.isVisible(mesh.id(2, 0, 2), Axis::X));
    EXPECT_FALSE(cutter.isVisible(mesh.id(2, 1, 0), Axis::X));
    EXPECT_FALSE(cutter.isVisible(mesh.id(1, 0, 0), Axis::Z));
}

TEST(VoxelMeshCutter, FailedCutLeavesVisibility)
{
    const VoxelMesh mesh = makeBox(1, 1, 3);
    VoxelMeshCutter cutter(mesh);
    // Cutting at the top layer cuts no link: CutError, no visibility.
    EXPECT_THROW(cutter.cut(mesh.id(0, 0, 2), Axis::Z), CutError);
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
        EXPECT_EQ(cutter.visibility(v), 0);
}
