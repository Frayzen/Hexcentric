#include "BoundaryDistance.hpp"
#include "TestUtils.hpp"

#include <algorithm>

using test::Index3;
using test::makeBox;

TEST(VoxelMesh, StartsEmpty)
{
    VoxelMesh mesh(4, 3, 2);
    EXPECT_EQ(mesh.size(), 24);
    EXPECT_EQ(mesh.voxelCount(), 0);
    for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 4; ++i)
                EXPECT_TRUE(mesh.isEmpty(i, j, k));
}

TEST(VoxelMesh, DefaultIsEmptyGrid)
{
    VoxelMesh mesh;
    EXPECT_EQ(mesh.size(), 0);
    EXPECT_EQ(mesh.voxelCount(), 0);
}

TEST(VoxelMesh, AddVoxelGivesDenseIdsBothWays)
{
    VoxelMesh mesh(4, 3, 2);
    const VoxelId a = mesh.addVoxel(0, 0, 0);
    const VoxelId b = mesh.addVoxel(1, 2, 1);
    const VoxelId c = mesh.addVoxel(Index3(3, 0, 1));
    EXPECT_EQ(a, 0);
    EXPECT_EQ(b, 1);
    EXPECT_EQ(c, 2);
    EXPECT_EQ(mesh.voxelCount(), 3);
    EXPECT_EQ(mesh.id(1, 2, 1), b);
    EXPECT_TRUE((mesh.position(c) == Index3(3, 0, 1)).all());
    EXPECT_TRUE(mesh.isValid(c));
    EXPECT_FALSE(mesh.isValid(3));
    EXPECT_FALSE(mesh.isValid(EMPTY_VOXEL));
}

TEST(VoxelMesh, AddingTwiceReturnsSameId)
{
    VoxelMesh mesh(2, 2, 2);
    const VoxelId a = mesh.addVoxel(1, 1, 1);
    EXPECT_EQ(mesh.addVoxel(1, 1, 1), a);
    EXPECT_EQ(mesh.voxelCount(), 1);
}

TEST(VoxelMesh, RemoveMovesLastIdIntoHole)
{
    VoxelMesh mesh(4, 3, 2);
    const VoxelId a = mesh.addVoxel(0, 0, 0);
    mesh.addVoxel(1, 2, 1);
    mesh.addVoxel(3, 0, 1);
    EXPECT_EQ(mesh.removeVoxel(0, 0, 0), a);
    EXPECT_EQ(mesh.voxelCount(), 2);
    EXPECT_TRUE(mesh.isEmpty(0, 0, 0));
    // The last voxel took the removed id.
    EXPECT_EQ(mesh.id(3, 0, 1), a);
    EXPECT_TRUE((mesh.position(a) == Index3(3, 0, 1)).all());
    // Removing an empty cell does nothing.
    EXPECT_EQ(mesh.removeVoxel(0, 0, 0), EMPTY_VOXEL);
    EXPECT_EQ(mesh.voxelCount(), 2);
}

TEST(VoxelMesh, RemoveLastVoxel)
{
    VoxelMesh mesh(2, 1, 1);
    mesh.addVoxel(0, 0, 0);
    const VoxelId b = mesh.addVoxel(1, 0, 0);
    EXPECT_EQ(mesh.removeVoxel(1, 0, 0), b);
    EXPECT_EQ(mesh.voxelCount(), 1);
    EXPECT_EQ(mesh.id(0, 0, 0), 0);
}

TEST(VoxelMesh, IdsStayConsistentAfterManyEdits)
{
    VoxelMesh mesh = makeBox(4, 4, 4);
    for (int i = 0; i < 4; ++i)
        mesh.removeVoxel(i, i, i);
    mesh.removeVoxel(0, 3, 1);
    ASSERT_EQ(mesh.voxelCount(), 64 - 5);
    for (VoxelId id = 0; id < mesh.voxelCount(); ++id)
        EXPECT_EQ(mesh.id(mesh.position(id)), id);
}

TEST(VoxelMesh, ClearAndResize)
{
    VoxelMesh mesh = makeBox(2, 2, 2);
    mesh.clear();
    EXPECT_EQ(mesh.voxelCount(), 0);
    EXPECT_TRUE(mesh.isEmpty(1, 1, 1));
    mesh.addVoxel(0, 0, 0);
    mesh.resize(3, 1, 1);
    EXPECT_EQ(mesh.size(), 3);
    EXPECT_EQ(mesh.voxelCount(), 0);
}

TEST(VoxelMesh, Contains)
{
    VoxelMesh mesh(2, 3, 4);
    EXPECT_TRUE(mesh.contains(0, 0, 0));
    EXPECT_TRUE(mesh.contains(1, 2, 3));
    EXPECT_FALSE(mesh.contains(2, 0, 0));
    EXPECT_FALSE(mesh.contains(-1, 0, 0));
    EXPECT_FALSE(mesh.contains(Index3(0, 0, 4)));
}

TEST(VoxelMesh, WorldMapping)
{
    VoxelMesh mesh(4, 4, 4, VoxelMesh::Vec3(0.5, 1.0, 2.0), VoxelMesh::Vec3(1, 2, 3));
    EXPECT_TRUE(mesh.cellCenter(0, 0, 0).isApprox(VoxelMesh::Vec3(1.25, 2.5, 4.0)));
    EXPECT_TRUE((mesh.worldToCell(VoxelMesh::Vec3(1.6, 2.1, 3.0)) == Index3(1, 0, 0)).all());
    EXPECT_TRUE((mesh.worldToCell(VoxelMesh::Vec3(0.9, 2.0, 3.0)) == Index3(-1, 0, 0)).all());
    EXPECT_TRUE(mesh.boundsMax().isApprox(VoxelMesh::Vec3(3, 6, 11)));
    const VoxelId id = mesh.addVoxel(1, 2, 3);
    EXPECT_TRUE(mesh.voxelCenter(id).isApprox(mesh.cellCenter(1, 2, 3)));
}

TEST(VoxelMesh, CornerHelpers)
{
    VoxelMesh mesh(2, 3, 4, VoxelMesh::Vec3::Constant(0.5));
    EXPECT_EQ(mesh.cornerCount(), 3 * 4 * 5);
    for (VoxelMesh::Index i = 0; i < mesh.cornerCount(); ++i)
        EXPECT_EQ(mesh.cornerIndex(mesh.cornerFromIndex(i)), i);
    EXPECT_TRUE(mesh.containsCorner(Index3(2, 3, 4)));
    EXPECT_FALSE(mesh.containsCorner(Index3(3, 0, 0)));
    EXPECT_TRUE(mesh.cornerPosition(Index3(2, 2, 2)).isApprox(VoxelMesh::Vec3(1, 1, 1)));
}

TEST(VoxelMesh, FaceCornersPointOutward)
{
    const Index3 cell(1, 1, 1);
    for (const Axis axis : {Axis::X, Axis::Y, Axis::Z})
        for (const int dir : {-1, 1})
        {
            const auto c = VoxelMesh::faceCorners(cell, axis, dir);
            const Eigen::Vector3d p0 = c[0].cast<double>().matrix();
            const Eigen::Vector3d n =
                (c[1].cast<double>().matrix() - p0).cross(c[3].cast<double>().matrix() - p0);
            const Eigen::Vector3d center = (cell.cast<double>() + 0.5).matrix();
            EXPECT_GT(n.dot(p0 - center), 0.0) << "axis " << int(axis) << " dir " << dir;
            const int a = static_cast<int>(axis);
            for (const auto& corner : c)
                EXPECT_EQ(corner[a], cell[a] + (dir > 0 ? 1 : 0));
        }
}

TEST(VoxelMesh, NeighbourCountsByConnectivity)
{
    const VoxelMesh mesh = makeBox(3, 3, 3);
    const VoxelId center = mesh.id(1, 1, 1);
    EXPECT_EQ(mesh.neighbours(center).size(), 6u);
    EXPECT_EQ(mesh.neighbours(center, Connectivity::Edge).size(), 18u);
    EXPECT_EQ(mesh.neighbours(center, Connectivity::Vertex).size(), 26u);
    const VoxelId corner = mesh.id(0, 0, 0);
    EXPECT_EQ(mesh.neighbours(corner).size(), 3u);
    EXPECT_EQ(mesh.neighbours(corner, Connectivity::Vertex).size(), 7u);
}

TEST(VoxelMesh, NeighboursAlongAxesAndMasks)
{
    const VoxelMesh mesh = makeBox(3, 3, 3);
    const VoxelId center = mesh.id(1, 1, 1);
    EXPECT_EQ(mesh.neighbours(center, Axis::X).size(), 2u);
    EXPECT_EQ(mesh.neighbours(center, AxisMask::X | AxisMask::Y).size(), 4u);
    EXPECT_EQ(mesh.neighbours(center, AxisMask::XY, Connectivity::Vertex).size(), 8u);
    EXPECT_EQ(mesh.neighbours(center, AxisMask::None).size(), 0u);
    EXPECT_EQ(mesh.neighbour(center, Axis::Z, +1), mesh.id(1, 1, 2));
    EXPECT_EQ(mesh.neighbour(center, Axis::Y, -1), mesh.id(1, 0, 1));
    EXPECT_EQ(mesh.neighbour(mesh.id(0, 0, 0), Axis::X, -1), EMPTY_VOXEL);
    EXPECT_EQ(mesh.neighbour(center, Index3(1, 1, 1)), mesh.id(2, 2, 2));
}

TEST(VoxelMesh, NeighboursSkipEmptyCells)
{
    VoxelMesh mesh = makeBox(3, 3, 3);
    mesh.removeVoxel(1, 1, 2);
    const VoxelId center = mesh.id(1, 1, 1);
    EXPECT_EQ(mesh.neighbours(center).size(), 5u);
    EXPECT_EQ(mesh.neighbour(center, Axis::Z, +1), EMPTY_VOXEL);
    // Around an empty cell.
    int count = 0;
    mesh.forEachNeighbour(Index3(1, 1, 2), [&](VoxelId) { ++count; });
    EXPECT_EQ(count, 5);
}

TEST(VoxelMesh, NeighboursIfWithOffset)
{
    const VoxelMesh mesh = makeBox(3, 3, 3);
    const VoxelId center = mesh.id(1, 1, 1);
    const auto above = mesh.neighboursIf(
        center, [](VoxelId, const Index3& offset) { return offset[2] == 1; },
        Connectivity::Vertex);
    EXPECT_EQ(above.size(), 9u);
    const auto even = mesh.neighboursIf(center, [](VoxelId n) { return n % 2 == 0; });
    for (const VoxelId n : even)
        EXPECT_EQ(n % 2, 0);
}

TEST(VoxelMesh, AxisMaskOperators)
{
    EXPECT_EQ(AxisMask::X | AxisMask::Y, AxisMask::XY);
    EXPECT_EQ(AxisMask::All & AxisMask::YZ, AxisMask::YZ);
    EXPECT_EQ(toMask(Axis::Z), AxisMask::Z);
    EXPECT_TRUE(hasAxis(AxisMask::XZ, Axis::Z));
    EXPECT_FALSE(hasAxis(AxisMask::XZ, Axis::Y));
}

TEST(VoxelMesh, SharpEdges)
{
    VoxelMesh mesh = makeBox(2, 2, 2);
    // Box ridge: 1 of the 4 cells around is filled.
    EXPECT_TRUE(mesh.isSharpEdge(Index3(0, 0, 0), Axis::Z));
    EXPECT_TRUE(mesh.isSharpEdge(Index3(0, 2, 2), Axis::X));
    EXPECT_FALSE(mesh.isSharpEdge(Index3(0, 2, 1), Axis::X)); // mid-height on a face
    // Middle of a face: 2 side by side, flat.
    EXPECT_FALSE(mesh.isSharpEdge(Index3(1, 0, 0), Axis::Z));
    // Inside: all 4 filled.
    EXPECT_FALSE(mesh.isSharpEdge(Index3(1, 1, 0), Axis::Z));
    // Outside the mesh: nothing filled.
    EXPECT_FALSE(mesh.isSharpEdge(Index3(2, 2, 2), Axis::X));

    // A notch makes a valley: 3 filled.
    mesh.removeVoxel(1, 1, 1);
    EXPECT_TRUE(mesh.isSharpEdge(Index3(1, 1, 1), Axis::Z));
    // Two diagonal cells: non-manifold, not sharp.
    VoxelMesh diag(2, 2, 1);
    diag.addVoxel(0, 0, 0);
    diag.addVoxel(1, 1, 0);
    EXPECT_FALSE(diag.isSharpEdge(Index3(1, 1, 0), Axis::Z));
}

TEST(BoundaryDistance, CountsFilledVoxelsToTheBoundary)
{
    // An L: a bar of 5 along X, and a column of 3 more above x = 0.
    VoxelMesh mesh(5, 1, 4);
    for (int i = 0; i < 5; ++i)
        mesh.addVoxel(i, 0, 0);
    for (int k = 1; k < 4; ++k)
        mesh.addVoxel(0, 0, k);
    const BoundaryDistances d = boundaryDistances(mesh);
    using A = std::array<std::int32_t, 6>; // X-, X+, Y-, Y+, Z-, Z+
    EXPECT_EQ(d(0, 0, 0), (A{0, 4, 0, 0, 0, 3}));
    EXPECT_EQ(d(2, 0, 0), (A{2, 2, 0, 0, 0, 0}));
    EXPECT_EQ(d(0, 0, 2), (A{0, 0, 0, 0, 2, 1}));
    EXPECT_EQ(d(1, 0, 1), A{}); // empty cell
    EXPECT_EQ(boundaryDepth(d(0, 0, 0)), 3);
    EXPECT_EQ(boundaryDepth(d(2, 0, 0)), 5);
    EXPECT_EQ(boundaryDepth(d(0, 0, 2)), 4);
    // The middle of the bar beats the corner of the L.
    EXPECT_EQ(deepestVoxel(mesh), mesh.id(2, 0, 0));
}

TEST(BoundaryDistance, DeepestIsCentralOnEachAxis)
{
    const VoxelMesh mesh = makeBox(5, 3, 3);
    EXPECT_EQ(deepestVoxel(mesh), mesh.id(2, 1, 1));
    // Even sizes: the first of the central voxels in grid order.
    EXPECT_EQ(deepestVoxel(makeBox(4, 4, 4)), makeBox(4, 4, 4).id(1, 1, 1));
    EXPECT_EQ(deepestVoxel(VoxelMesh(2, 2, 2)), EMPTY_VOXEL);
}

TEST(BoundaryDistance, DeepestFillsEveryOctant)
{
    // A 4 x 4 x 4 box missing its high octant: the deepest voxel overall is
    // the inner corner (1, 1, 1), but its planes leave that octant empty.
    VoxelMesh mesh(4, 4, 4);
    for (int k = 0; k < 4; ++k)
        for (int j = 0; j < 4; ++j)
            for (int i = 0; i < 4; ++i)
                if (i < 2 || j < 2 || k < 2)
                    mesh.addVoxel(i, j, k);
    const FilledCounter filled(mesh);
    EXPECT_FALSE(filled.fillsEveryOctant(Index3(1, 1, 1)));
    EXPECT_EQ(filled.count(Index3(0, 0, 0), Index3(4, 4, 4)), mesh.voxelCount());
    EXPECT_EQ(filled.count(Index3(2, 2, 2), Index3(4, 4, 4)), 0);

    const VoxelId v = deepestVoxel(mesh);
    ASSERT_NE(v, EMPTY_VOXEL);
    EXPECT_TRUE(filled.fillsEveryOctant(mesh.position(v)));

    // The first cut through it closes a box.
    VoxelMeshCutter cutter(mesh);
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
        cutter.cut(v, a);
    EXPECT_FALSE(cutter.primaryRegions().empty());
}
