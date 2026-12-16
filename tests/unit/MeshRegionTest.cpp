#include "MeshRegion.hpp"
#include "TestUtils.hpp"

using test::areaSum;
using test::makeBox;

TEST(MeshRegion, HoldsVoxelsAndMesh)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    MeshRegion region(mesh, {0, 1, 2});
    EXPECT_EQ(&region.mesh(), &mesh);
    EXPECT_EQ(region.size(), 3u);
    EXPECT_FALSE(region.empty());
    EXPECT_TRUE(region.isLeaf());
}

TEST(MeshRegion, ChildTree)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    MeshRegion root(mesh, {0, 1, 2, 3});
    MeshRegion& a = root.addChild({0, 1});
    MeshRegion& b = root.addChild({2, 3});
    a.addChild({0});
    EXPECT_EQ(root.childCount(), 2u);
    EXPECT_EQ(&root.child(0), &a);
    EXPECT_EQ(&root.child(1), &b);
    EXPECT_EQ(&a.child(0).mesh(), &mesh);
    EXPECT_FALSE(a.isLeaf());
    EXPECT_TRUE(b.isLeaf());

    // Children keep their address when siblings are added.
    root.addChild({});
    EXPECT_EQ(&root.child(0), &a);

    root.removeChild(0);
    EXPECT_EQ(&root.child(0), &b);
    root.clearChildren();
    EXPECT_TRUE(root.isLeaf());
}

TEST(MeshRegionBoundaries, CubeSkin)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    MeshRegion region(mesh, {0, 1, 2, 3, 4, 5, 6, 7});
    const auto& skin = region.boundaries();
    EXPECT_EQ(&skin.region(), &region);
    EXPECT_EQ(skin.cellCount(), 24u);
    EXPECT_EQ(skin.pointCount(), 26u);
    EXPECT_LT(areaSum(skin).norm(), 1e-12);
    for (std::size_t q = 0; q < skin.cellCount(); ++q)
        EXPECT_EQ(skin.group(static_cast<QuadMesh::CellId>(q)), MeshRegionBoundaries::Surface);
}

TEST(MeshRegionBoundaries, NormalsPointOutward)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    MeshRegion region(mesh, {0, 1, 2, 3, 4, 5, 6, 7});
    const auto& skin = region.boundaries();
    const Eigen::Vector3d center(1, 1, 1);
    for (const auto& f : skin.cells())
    {
        const Eigen::Vector3d a = skin.point(f[0]), b = skin.point(f[1]), c = skin.point(f[2]);
        EXPECT_GT((b - a).cross(c - a).dot((a + c) / 2 - center), 0.0);
    }
}

TEST(MeshRegionBoundaries, InterfaceWithRestOfMesh)
{
    const VoxelMesh mesh = makeBox(2, 1, 1);
    MeshRegion left(mesh, {mesh.id(0, 0, 0)});
    const auto& skin = left.boundaries();
    ASSERT_EQ(skin.cellCount(), 6u);
    int interfaces = 0;
    for (std::size_t q = 0; q < skin.cellCount(); ++q)
        interfaces += skin.group(static_cast<QuadMesh::CellId>(q)) == MeshRegionBoundaries::Interface;
    EXPECT_EQ(interfaces, 1);
}

TEST(MeshRegionBoundaries, PointCornersMatchPositions)
{
    const VoxelMesh mesh = makeBox(2, 2, 1);
    MeshRegion region(mesh, {0, 1, 2, 3});
    const auto& skin = region.boundaries();
    for (QuadMesh::PointId p = 0; p < static_cast<QuadMesh::PointId>(skin.pointCount()); ++p)
        EXPECT_TRUE(skin.point(p).isApprox(
            mesh.cornerPosition(mesh.cornerFromIndex(skin.pointCorner(p)))));
}

TEST(MeshRegionBoundaries, CachedAndDroppedOnEdit)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    MeshRegion region(mesh, {0, 1, 2, 3, 4, 5, 6, 7});
    const MeshRegionBoundaries* first = &region.boundaries();
    EXPECT_EQ(&region.boundaries(), first);
    region.voxels().pop_back();
    EXPECT_EQ(region.boundaries().cellCount(), 24u); // a missing corner voxel: 3 out, 3 in
}

TEST(MeshRegionBoundaries, EmptyRegionHasNoSkin)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    MeshRegion region(mesh);
    EXPECT_TRUE(region.boundaries().empty());
}
