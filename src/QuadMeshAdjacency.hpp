#pragma once

#include "MeshTraits.hpp"
#include "QuadMesh.hpp"

#include <cstdint>
#include <utility>
#include <unordered_map>
#include <vector>

/// Edge adjacency of a QuadMesh: quads are neighbours when they share an edge
/// (the same two points). Non-manifold edges link all the quads around them.
///
/// Lets generic algorithms (Flooder...) walk across a quad surface. The quad
/// mesh must outlive this object and not change while it is used.
class QuadMeshAdjacency
{
public:
    using QuadId = QuadMesh::QuadId;
    using PointId = QuadMesh::PointId;

    explicit QuadMeshAdjacency(const QuadMesh& mesh)
        : mesh_(mesh)
    {
        for (QuadId q = 0; q < static_cast<QuadId>(mesh.quadCount()); ++q)
            for (int e = 0; e < 4; ++e)
            {
                const auto [a, b] = edge(q, e);
                quadsOfEdge_[key(a, b)].push_back(q);
            }
    }

    const QuadMesh& mesh() const { return mesh_; }

    /// Points of edge e (0..3) of quad q: corners e and e + 1.
    std::pair<PointId, PointId> edge(QuadId q, int e) const
    {
        const QuadMesh::Quad& quad = mesh_.quad(q);
        return {quad[static_cast<std::size_t>(e)], quad[static_cast<std::size_t>((e + 1) % 4)]};
    }

    /// Calls f(neighbour, a, b) for each quad sharing edge (a, b) with quad q.
    template <typename F>
    void forEachNeighbour(QuadId q, F&& f) const
    {
        for (int e = 0; e < 4; ++e)
        {
            const auto [a, b] = edge(q, e);
            for (const QuadId n : quadsOfEdge_.at(key(a, b)))
                if (n != q)
                    f(n, a, b);
        }
    }

private:
    static std::uint64_t key(PointId a, PointId b)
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
    using Id = QuadMesh::QuadId;
    static constexpr Id invalid = -1;

    static std::size_t elementCount(const QuadMeshAdjacency& adj)
    {
        return adj.mesh().quadCount();
    }
    static std::size_t index(Id id) { return static_cast<std::size_t>(id); }

    template <typename F>
    static void forEachNeighbour(const QuadMeshAdjacency& adj, Id id, F&& f)
    {
        adj.forEachNeighbour(id, [&](Id n, QuadMesh::PointId, QuadMesh::PointId) { f(n); });
    }
};
