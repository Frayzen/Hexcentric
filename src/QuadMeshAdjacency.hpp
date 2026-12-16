#pragma once

#include "CellMesh.hpp"
#include "MeshTraits.hpp"

#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

/// Edge adjacency of a QuadMesh: quads sharing an edge (the same two points)
/// are neighbours. Non-manifold edges link all the quads around them. Lets
/// generic algorithms (Flooder...) walk across a quad surface. The mesh must
/// outlive this object and not change while it is used.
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

    /// Calls f(neighbour, a, b) for each quad sharing edge (a, b) with quad q.
    template <typename F>
    void forEachNeighbour(QuadId q, F&& f) const
    {
        for (int e = 0; e < 4; ++e)
        {
            const auto [a, b] = edge(q, e);
            for (const QuadId n : quadsOfEdge_.at(edgeKey(a, b)))
                if (n != q)
                    f(n, a, b);
        }
    }

private:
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
