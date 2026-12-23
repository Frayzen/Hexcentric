#pragma once

#include "CellMesh.hpp"
#include "MeshRegionBoundaries.hpp"
#include "MeshTraits.hpp"

#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

/// Edge adjacency of the boundary quads of a set of voxels
/// (MeshRegionBoundaries): quads sharing an edge (the same two points) are
/// neighbours unless their normals are opposite, or, where two voxels of the
/// set touch only along the edge (4 quads meet there), they are two faces of
/// one of them, or faces of both going around an empty cell. Quads must face
/// outwards (quadNormal) and be axis aligned.
/// Lets generic algorithms (Flooder...) walk across a quad surface. The mesh
/// must outlive this object and not change while it is used.
class QuadMeshAdjacency
{
public:
    using QuadId = QuadMesh::CellId;
    using PointId = QuadMesh::PointId;

    explicit QuadMeshAdjacency(const QuadMesh& mesh)
        : mesh_(mesh)
    {
        for (QuadId q = 0; q < static_cast<QuadId>(mesh.cellCount()); ++q)
            for (int e = 0; e < 4; ++e)
            {
                const auto [a, b] = edge(q, e);
                quadsOfEdge_[edgeKey(a, b)].push_back(q);
            }
    }

    const QuadMesh& mesh() const { return mesh_; }

    /// Points of edge e (0..3) of quad q: its corners e and e + 1.
    std::pair<PointId, PointId> edge(QuadId q, int e) const
    {
        const QuadMesh::Cell& quad = mesh_.cell(q);
        return {quad[e], quad[(e + 1) % 4]};
    }

    /// Calls f(neighbour, a, b) for each quad sharing edge (a, b) with quad q
    /// on the same sheet.
    template <typename F>
    void forEachNeighbour(QuadId q, F&& f) const
    {
        for (int e = 0; e < 4; ++e)
        {
            const auto [a, b] = edge(q, e);
            const std::vector<QuadId>& around = quadsOfEdge_.at(edgeKey(a, b));
            for (const QuadId n : around)
                if (n != q && areNeighbours(q, n, a, b, around.size()))
                    f(n, a, b);
        }
    }

private:
    /// Quads q and n around edge (a, b), where `quadsAround` quads meet.
    bool areNeighbours(QuadId q, QuadId n, PointId a, PointId b, std::size_t quadsAround) const
    {
        const double alignment = quadNormal(mesh_, q).dot(quadNormal(mesh_, n));
        if (alignment != 0.0)
            return alignment > 0.0;
        // 4 quads meet exactly when the diagonal voxels are both in the set.
        const bool diagonalInSet = quadsAround > 2;
        if (isSameVoxel(q, n, a, b))
            return !diagonalInSet;
        // Faces of two diagonal voxels both facing the cell they go around:
        // it must be a voxel of another region, not empty.
        return !diagonalInSet || mesh_.group(q) == MeshRegionBoundaries::Interface;
    }

    /// Whether perpendicular quads q and n around edge (a, b) are faces of the
    /// same voxel: n lies behind q, against q's outward normal.
    bool isSameVoxel(QuadId q, QuadId n, PointId a, PointId b) const
    {
        const Eigen::Vector3d edgeMiddle = 0.5 * (mesh_.point(a) + mesh_.point(b));
        return (centroid(n) - edgeMiddle).dot(quadNormal(mesh_, q)) < 0.0;
    }

    Eigen::Vector3d centroid(QuadId q) const
    {
        Eigen::Vector3d sum = Eigen::Vector3d::Zero();
        for (const PointId p : mesh_.cell(q))
            sum += mesh_.point(p);
        return sum / 4.0;
    }

    static std::uint64_t edgeKey(PointId a, PointId b)
    {
        if (a > b)
            std::swap(a, b);
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(a)) << 32) |
               static_cast<std::uint32_t>(b);
    }

    const QuadMesh& mesh_;
    std::unordered_map<std::uint64_t, std::vector<QuadId>> quadsOfEdge_;
};

template <>
struct MeshTraits<QuadMeshAdjacency>
{
    using Id = QuadMesh::CellId;
    static constexpr Id invalid = -1;

    static std::size_t elementCount(const QuadMeshAdjacency& adjacency)
    {
        return adjacency.mesh().cellCount();
    }
    static std::size_t index(Id id) { return static_cast<std::size_t>(id); }

    template <typename F>
    static void forEachNeighbour(const QuadMeshAdjacency& adjacency, Id id, F&& f)
    {
        adjacency.forEachNeighbour(id, [&](Id n, QuadMesh::PointId, QuadMesh::PointId) { f(n); });
    }
};
