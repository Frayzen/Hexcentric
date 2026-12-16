#include "Flooder.hpp"
#include "CellMesh.hpp"
#include "QuadMeshAdjacency.hpp"

#include <gtest/gtest.h>

#include <set>

namespace
{

/// A 3 x 1 strip of unit quads in the z = 0 plane.
QuadMesh strip()
{
    QuadMesh mesh;
    for (int x = 0; x <= 3; ++x)
        for (int y = 0; y <= 1; ++y)
            mesh.addPoint(Eigen::Vector3d(x, y, 0));
    auto p = [](int x, int y) { return static_cast<QuadMesh::PointId>(2 * x + y); };
    for (int x = 0; x < 3; ++x)
        mesh.addCell({p(x, 0), p(x + 1, 0), p(x + 1, 1), p(x, 1)}, x);
    return mesh;
}

} // namespace

TEST(QuadMesh, StoresPointsQuadsAndGroups)
{
    const QuadMesh mesh = strip();
    EXPECT_EQ(mesh.pointCount(), 8u);
    EXPECT_EQ(mesh.cellCount(), 3u);
    EXPECT_EQ(mesh.group(2), 2);
    EXPECT_TRUE(mesh.point(mesh.cell(1)[1]).isApprox(Eigen::Vector3d(2, 0, 0)));
}

TEST(QuadMesh, Clear)
{
    QuadMesh mesh = strip();
    mesh.clear();
    EXPECT_TRUE(mesh.empty());
    EXPECT_EQ(mesh.pointCount(), 0u);
}

TEST(QuadMeshAdjacency, SharedEdges)
{
    const QuadMesh mesh = strip();
    const QuadMeshAdjacency adj(mesh);
    std::set<QuadMesh::CellId> n1;
    adj.forEachNeighbour(1, [&](QuadMesh::CellId n, QuadMesh::PointId, QuadMesh::PointId) {
        n1.insert(n);
    });
    EXPECT_EQ(n1, (std::set<QuadMesh::CellId>{0, 2}));

    int n0 = 0;
    adj.forEachNeighbour(0, [&](QuadMesh::CellId, QuadMesh::PointId, QuadMesh::PointId) { ++n0; });
    EXPECT_EQ(n0, 1);
}

TEST(QuadMeshAdjacency, FloodAcrossSurface)
{
    const QuadMesh mesh = strip();
    const QuadMeshAdjacency adj(mesh);
    Flooder<QuadMeshAdjacency> flooder(adj);
    EXPECT_EQ(flooder.flood(0).size(), 3u);
    EXPECT_EQ(flooder.depth(2), 2u);
}
