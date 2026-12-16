#include "ShortestPath.hpp"
#include "TestUtils.hpp"

using test::Index3;
using test::makeBox;

namespace
{

/// Axis of the grid edge between neighbouring corners i and j, and its lower end.
std::pair<int, Index3> gridEdge(const VoxelMesh& mesh, VoxelMesh::Index i, VoxelMesh::Index j)
{
    const Index3 ci = mesh.cornerFromIndex(i), cj = mesh.cornerFromIndex(j);
    int a = 0;
    while (ci[a] == cj[a])
        ++a;
    return {a, ci.min(cj)};
}

} // namespace

TEST(ShortestPath, StraightLine)
{
    const VoxelMesh mesh = makeBox(4, 1, 1);
    const VoxelCornerGraph graph{mesh};
    const auto path = shortestPath(graph, mesh.cornerIndex(Index3(0, 0, 0)),
                                   mesh.cornerIndex(Index3(4, 0, 0)),
                                   [](auto, auto) { return 1.0; });
    ASSERT_EQ(path.size(), 5u);
    for (int x = 0; x <= 4; ++x)
        EXPECT_EQ(path[static_cast<std::size_t>(x)], mesh.cornerIndex(Index3(x, 0, 0)));
}

TEST(ShortestPath, SameStartAndEnd)
{
    const VoxelMesh mesh = makeBox(1, 1, 1);
    const VoxelCornerGraph graph{mesh};
    const auto path = shortestPath(graph, VoxelMesh::Index(0), VoxelMesh::Index(0),
                                   [](auto, auto) { return 1.0; });
    EXPECT_EQ(path, std::vector<VoxelMesh::Index>{0});
}

TEST(ShortestPath, ForbiddenStepsAndUnreachable)
{
    const VoxelMesh mesh = makeBox(2, 2, 1);
    const VoxelCornerGraph graph{mesh};
    // Only steps in the z = 0 plane, avoiding the center corner.
    const auto center = mesh.cornerIndex(Index3(1, 1, 0));
    auto cost = [&](VoxelMesh::Index i, VoxelMesh::Index j) {
        if (mesh.cornerFromIndex(i)[2] != 0 || mesh.cornerFromIndex(j)[2] != 0 || j == center)
            return -1.0;
        return 1.0;
    };
    const auto path = shortestPath(graph, mesh.cornerIndex(Index3(0, 1, 0)),
                                   mesh.cornerIndex(Index3(2, 1, 0)), cost);
    EXPECT_EQ(path.size(), 5u); // around the center
    EXPECT_TRUE(shortestPath(graph, mesh.cornerIndex(Index3(0, 0, 0)), center, cost).empty());
}

TEST(ShortestPath, CheaperEdgesWinAmongEqualLengths)
{
    // On the y = 0 face of a 2 x 1 x 2 box, from corner (0, 0, 0) to (2, 0, 2):
    // every 4-step path ties, but only those along the face's border follow
    // sharp edges.
    const VoxelMesh mesh = makeBox(2, 1, 2);
    const VoxelCornerGraph graph{mesh};
    auto cost = [&](VoxelMesh::Index i, VoxelMesh::Index j) {
        const auto [a, lo] = gridEdge(mesh, i, j);
        if (mesh.cornerFromIndex(i)[1] != 0 || mesh.cornerFromIndex(j)[1] != 0)
            return -1.0;
        return mesh.isSharpEdge(lo, static_cast<Axis>(a)) ? 0.95 : 1.0;
    };
    const auto path = shortestPath(graph, mesh.cornerIndex(Index3(0, 0, 0)),
                                   mesh.cornerIndex(Index3(2, 0, 2)), cost);
    ASSERT_EQ(path.size(), 5u);
    for (std::size_t i = 0; i + 1 < path.size(); ++i)
    {
        const auto [a, lo] = gridEdge(mesh, path[i], path[i + 1]);
        EXPECT_TRUE(mesh.isSharpEdge(lo, static_cast<Axis>(a))) << "step " << i;
    }
}
