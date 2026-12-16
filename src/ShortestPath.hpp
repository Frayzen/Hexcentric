#pragma once

#include "MeshTraits.hpp"

#include <functional>
#include <limits>
#include <queue>
#include <unordered_map>
#include <vector>

/// Cheapest path between two elements of any mesh with a MeshTraits
/// specialization (Dijkstra).
///
/// `cost(from, to)` gives the cost of stepping between two neighbours; a
/// negative or infinite cost forbids the step. Costs must not be negative
/// otherwise.
///
/// Only the elements explored are stored, so a search on a large mesh between
/// close elements stays cheap. Ties are broken deterministically (by lower
/// index).
///
/// Returns the elements from `from` to `to`, both included, or an empty
/// vector if `to` cannot be reached.
template <typename Mesh, typename Cost>
std::vector<typename MeshTraits<Mesh>::Id> shortestPath(const Mesh& mesh,
                                                        typename MeshTraits<Mesh>::Id from,
                                                        typename MeshTraits<Mesh>::Id to,
                                                        Cost&& cost)
{
    using Traits = MeshTraits<Mesh>;
    using Id = typename Traits::Id;
    constexpr double inf = std::numeric_limits<double>::infinity();

    struct Entry
    {
        double dist;
        std::size_t index;
        Id id;
        bool operator>(const Entry& o) const
        {
            return dist != o.dist ? dist > o.dist : index > o.index;
        }
    };

    std::unordered_map<std::size_t, double> dist;
    std::unordered_map<std::size_t, Id> previous;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;

    dist[Traits::index(from)] = 0.0;
    queue.push({0.0, Traits::index(from), from});

    while (!queue.empty())
    {
        const Entry e = queue.top();
        queue.pop();
        if (e.dist > dist[e.index])
            continue; // outdated entry
        if (e.id == to)
            break;

        Traits::forEachNeighbour(mesh, e.id, [&](Id n) {
            const double step = cost(e.id, n);
            if (!(step >= 0.0) || step == inf)
                return;
            const std::size_t ni = Traits::index(n);
            const double d = e.dist + step;
            const auto it = dist.find(ni);
            if (it == dist.end() || d < it->second)
            {
                dist[ni] = d;
                previous[ni] = e.id;
                queue.push({d, ni, n});
            }
        });
    }

    if (dist.find(Traits::index(to)) == dist.end())
        return {};

    std::vector<Id> path{to};
    while (path.back() != from)
        path.push_back(previous.at(Traits::index(path.back())));
    return {path.rbegin(), path.rend()};
}
