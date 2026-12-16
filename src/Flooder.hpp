#pragma once

#include "MeshTraits.hpp"

#include <cassert>
#include <cstddef>
#include <deque>
#include <functional>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

/// Breadth-first flood over the elements of any mesh with a MeshTraits
/// specialization.
///
/// Starting from one or more seeds, the flood spreads to neighbours, in order of
/// increasing distance (depth) from the seeds. What it spreads through is
/// configurable:
///   - neighbourhood: which elements are neighbours (default: MeshTraits);
///   - filter:        whether the flood may step from one element to another;
///   - max depth:     how far from the seeds it may go.
///
///     Flooder<VoxelMesh> flooder(mesh);
///     flooder.setNeighbourhood(voxelNeighbourhood(Connectivity::Vertex))
///            .setFilter([&](VoxelId to) { return material(to) == Material::Bone; })
///            .setMaxDepth(10);
///     std::vector<VoxelId> region = flooder.flood(seed);
///
/// After a flood, visited(id), depth(id) and order() describe the result
/// until the next flood.
template <typename Mesh>
class Flooder
{
public:
    using Traits = MeshTraits<Mesh>;
    using Id = typename Traits::Id;
    using Depth = std::size_t;

    /// Calls visit(neighbour) for each neighbour of `id`.
    using Neighbourhood =
        std::function<void(const Mesh& mesh, Id id, const std::function<void(Id)>& visit)>;
    /// Whether the flood may step from `from` to its neighbour `to`.
    using Filter = std::function<bool(Id from, Id to)>;

    static constexpr Depth unreached = std::numeric_limits<Depth>::max();

    explicit Flooder(const Mesh& mesh)
        : mesh_(mesh)
    {
        resetNeighbourhood();
    }

    // --- Configuration ------------------------------------------------------

    /// `f(mesh, id, visit)` must call visit(neighbour) for each neighbour.
    Flooder& setNeighbourhood(Neighbourhood f)
    {
        neighbourhood_ = std::move(f);
        return *this;
    }

    /// Back to the mesh's default neighbourhood (MeshTraits::forEachNeighbour).
    Flooder& resetNeighbourhood()
    {
        neighbourhood_ = [](const Mesh& mesh, Id id, const std::function<void(Id)>& visit) {
            Traits::forEachNeighbour(mesh, id, visit);
        };
        return *this;
    }

    /// `f` takes (Id to) or (Id from, Id to) and returns whether the flood may
    /// enter `to`. Seeds are always entered.
    template <typename F>
    Flooder& setFilter(F f)
    {
        if constexpr (std::is_invocable_r_v<bool, F&, Id, Id>)
            filter_ = std::move(f);
        else
        {
            static_assert(std::is_invocable_r_v<bool, F&, Id>,
                          "Flooder filter must take (Id to) or (Id from, Id to) and return bool");
            filter_ = [f = std::move(f)](Id, Id to) mutable { return f(to); };
        }
        return *this;
    }

    Flooder& clearFilter()
    {
        filter_ = nullptr;
        return *this;
    }

    /// Elements farther than `depth` steps from every seed are not reached.
    /// Seeds are at depth 0.
    Flooder& setMaxDepth(Depth depth)
    {
        maxDepth_ = depth;
        return *this;
    }

    Flooder& clearMaxDepth() { return setMaxDepth(unreached); }

    // --- Flooding -----------------------------------------------------------

    /// Floods from `seeds`, calling visit on each reached element in BFS
    /// order. visit takes (Id) or (Id, Depth) and may return bool: false stops
    /// the flood. Returns the reached elements in visit order.
    template <typename Visit>
    const std::vector<Id>& flood(const std::vector<Id>& seeds, Visit&& visit)
    {
        reset();

        std::deque<Id> queue;
        for (const Id seed : seeds)
            if (enter(seed, 0))
                queue.push_back(seed);

        while (!queue.empty())
        {
            const Id id = queue.front();
            queue.pop_front();
            order_.push_back(id);

            if (!invokeVisit(visit, id, depth(id)))
                break;

            const Depth next = depth(id) + 1;
            if (next > maxDepth_)
                continue;

            neighbourhood_(mesh_, id, [&](Id n) {
                if (visited(n) || (filter_ && !filter_(id, n)))
                    return;
                if (enter(n, next))
                    queue.push_back(n);
            });
        }
        return order_;
    }

    template <typename Visit>
    const std::vector<Id>& flood(Id seed, Visit&& visit)
    {
        return flood(std::vector<Id>{seed}, std::forward<Visit>(visit));
    }

    const std::vector<Id>& flood(const std::vector<Id>& seeds)
    {
        return flood(seeds, [](Id) {});
    }

    const std::vector<Id>& flood(Id seed) { return flood(std::vector<Id>{seed}); }

    // --- Result of the last flood -------------------------------------------

    bool visited(Id id) const { return depth(id) != unreached; }

    /// Steps from the nearest seed, or `unreached`.
    Depth depth(Id id) const
    {
        const std::size_t i = Traits::index(id);
        return i < depths_.size() ? depths_[i] : unreached;
    }

    /// Reached elements, in visit order.
    const std::vector<Id>& order() const { return order_; }

    const Mesh& mesh() const { return mesh_; }

private:
    void reset()
    {
        depths_.assign(Traits::elementCount(mesh_), unreached);
        order_.clear();
    }

    /// Marks `id` as reached at `depth`. False if it was already reached or
    /// is not a valid element.
    bool enter(Id id, Depth depth)
    {
        if (id == Traits::invalid)
            return false;
        const std::size_t i = Traits::index(id);
        assert(i < depths_.size());
        if (depths_[i] != unreached)
            return false;
        depths_[i] = depth;
        return true;
    }

    template <typename Visit>
    static bool invokeVisit(Visit& visit, Id id, Depth depth)
    {
        if constexpr (std::is_invocable_v<Visit&, Id, Depth>)
            return callAndContinue(visit, id, depth);
        else
        {
            static_assert(std::is_invocable_v<Visit&, Id>,
                          "Flooder visit must take (Id) or (Id, Depth)");
            return callAndContinue(visit, id);
        }
    }

    /// Calls f; a bool result says whether to continue, anything else continues.
    template <typename F, typename... Args>
    static bool callAndContinue(F& f, Args&&... args)
    {
        if constexpr (std::is_same_v<std::invoke_result_t<F&, Args...>, bool>)
            return f(std::forward<Args>(args)...);
        else
        {
            f(std::forward<Args>(args)...);
            return true;
        }
    }

    const Mesh& mesh_;
    Neighbourhood neighbourhood_;
    Filter filter_;
    Depth maxDepth_ = unreached;

    std::vector<Depth> depths_; // per element index; unreached if not visited
    std::vector<Id> order_;
};
