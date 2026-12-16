#include "Flooder.hpp"
#include "TestUtils.hpp"

using test::makeBox;

namespace
{

/// A 5 x 5 x 1 plate with a wall at x = 2, open only at y = 4.
VoxelMesh wallWithGap()
{
    VoxelMesh mesh(5, 5, 1);
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i)
            if (i != 2 || j == 4)
                mesh.addVoxel(i, j, 0);
    return mesh;
}

} // namespace

TEST(Flooder, ReachesEverythingConnected)
{
    const VoxelMesh mesh = wallWithGap();
    Flooder<VoxelMesh> flooder(mesh);
    EXPECT_EQ(flooder.flood(mesh.id(0, 0, 0)).size(), static_cast<std::size_t>(mesh.voxelCount()));
}

TEST(Flooder, DepthIsShortestPathLength)
{
    const VoxelMesh mesh = wallWithGap();
    Flooder<VoxelMesh> flooder(mesh);
    flooder.flood(mesh.id(0, 0, 0));
    EXPECT_EQ(flooder.depth(mesh.id(0, 0, 0)), 0u);
    EXPECT_EQ(flooder.depth(mesh.id(1, 0, 0)), 1u);
    EXPECT_EQ(flooder.depth(mesh.id(4, 0, 0)), 12u); // around the wall, through (2, 4)
}

TEST(Flooder, OrderIsBreadthFirst)
{
    const VoxelMesh mesh = makeBox(6, 6, 1);
    Flooder<VoxelMesh> flooder(mesh);
    const auto& order = flooder.flood(mesh.id(0, 0, 0));
    for (std::size_t i = 1; i < order.size(); ++i)
        EXPECT_LE(flooder.depth(order[i - 1]), flooder.depth(order[i]));
}

TEST(Flooder, MaxDepth)
{
    const VoxelMesh mesh = wallWithGap();
    Flooder<VoxelMesh> flooder(mesh);
    flooder.setMaxDepth(2);
    EXPECT_EQ(flooder.flood(mesh.id(0, 0, 0)).size(), 5u);
    flooder.clearMaxDepth();
    EXPECT_EQ(flooder.flood(mesh.id(0, 0, 0)).size(), static_cast<std::size_t>(mesh.voxelCount()));
}

TEST(Flooder, FilterOnTarget)
{
    const VoxelMesh mesh = wallWithGap();
    Flooder<VoxelMesh> flooder(mesh);
    flooder.setFilter([&](VoxelId to) { return mesh.position(to)[0] < 2; });
    EXPECT_EQ(flooder.flood(mesh.id(0, 0, 0)).size(), 10u);
    EXPECT_FALSE(flooder.visited(mesh.id(4, 4, 0)));
    EXPECT_EQ(flooder.depth(mesh.id(4, 4, 0)), Flooder<VoxelMesh>::unreached);
}

TEST(Flooder, FilterOnStep)
{
    const VoxelMesh mesh = makeBox(4, 1, 1);
    Flooder<VoxelMesh> flooder(mesh);
    // Only steps towards +x.
    flooder.setFilter([&](VoxelId from, VoxelId to) {
        return mesh.position(to)[0] > mesh.position(from)[0];
    });
    EXPECT_EQ(flooder.flood(mesh.id(1, 0, 0)).size(), 3u);
    EXPECT_FALSE(flooder.visited(mesh.id(0, 0, 0)));
}

TEST(Flooder, CustomNeighbourhood)
{
    const VoxelMesh mesh = makeBox(3, 3, 3);
    Flooder<VoxelMesh> flooder(mesh);
    flooder.setNeighbourhood(voxelNeighbourhood(Connectivity::Face, AxisMask::X));
    EXPECT_EQ(flooder.flood(mesh.id(0, 1, 1)).size(), 3u);
    flooder.setNeighbourhood(voxelNeighbourhood(Connectivity::Vertex));
    flooder.setMaxDepth(1);
    EXPECT_EQ(flooder.flood(mesh.id(1, 1, 1)).size(), 27u);
    flooder.resetNeighbourhood();
    EXPECT_EQ(flooder.flood(mesh.id(1, 1, 1)).size(), 7u);
}

TEST(Flooder, VisitCanStop)
{
    const VoxelMesh mesh = makeBox(10, 1, 1);
    Flooder<VoxelMesh> flooder(mesh);
    int visited = 0;
    flooder.flood(mesh.id(0, 0, 0), [&](VoxelId, std::size_t depth) {
        ++visited;
        return depth < 3;
    });
    EXPECT_EQ(visited, 4);
    EXPECT_EQ(flooder.order().size(), 4u);
}

TEST(Flooder, MultipleSeeds)
{
    const VoxelMesh mesh = makeBox(9, 1, 1);
    Flooder<VoxelMesh> flooder(mesh);
    flooder.flood({mesh.id(0, 0, 0), mesh.id(8, 0, 0)});
    EXPECT_EQ(flooder.depth(mesh.id(0, 0, 0)), 0u);
    EXPECT_EQ(flooder.depth(mesh.id(8, 0, 0)), 0u);
    EXPECT_EQ(flooder.depth(mesh.id(4, 0, 0)), 4u);
    EXPECT_EQ(flooder.depth(mesh.id(6, 0, 0)), 2u);
}

TEST(Flooder, InvalidSeedIsIgnored)
{
    const VoxelMesh mesh = makeBox(2, 1, 1);
    Flooder<VoxelMesh> flooder(mesh);
    EXPECT_TRUE(flooder.flood(EMPTY_VOXEL).empty());
}

TEST(Flooder, CornerGraph)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    const VoxelCornerGraph graph{mesh};
    Flooder<VoxelCornerGraph> flooder(graph);
    const auto origin = mesh.cornerIndex(VoxelMesh::Index3(0, 0, 0));
    EXPECT_EQ(flooder.flood(origin).size(), static_cast<std::size_t>(mesh.cornerCount()));
    EXPECT_EQ(flooder.depth(mesh.cornerIndex(VoxelMesh::Index3(2, 2, 2))), 6u);
}
