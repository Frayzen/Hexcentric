#include "CutFinder.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <stdexcept>

CutCandidate findCutCandidate(const VoxelMeshCutter& cutter, const std::vector<Cubifier>& cubifiers,
                              double quantile)
{
    if (!(quantile >= 0.0 && quantile <= 1.0))
        throw std::invalid_argument("findCutCandidate: quantile must be in [0, 1]");

    const VoxelMesh& mesh = cutter.mesh();
    const std::size_t voxelCount = static_cast<std::size_t>(mesh.voxelCount());
    CutCandidate out;

    // 1. Heuristic per voxel (a voxel is in at most one primary region).
    struct Source
    {
        std::size_t cubifier;
        int hex;
    };
    std::vector<double> value(voxelCount, std::numeric_limits<double>::infinity());
    std::vector<Source> source(voxelCount, Source{0, -1});
    std::vector<double> finite;
    for (std::size_t c = 0; c < cubifiers.size(); ++c)
    {
        const std::vector<double> h = cubifiers[c].cutHeuristic();
        for (std::size_t i = 0; i < h.size(); ++i)
        {
            const auto v = static_cast<std::size_t>(cubifiers[c].hexVoxels()[i]);
            value[v] = h[i];
            source[v] = Source{c, static_cast<int>(i)};
            if (std::isfinite(h[i]))
                finite.push_back(h[i]);
        }
    }
    if (finite.empty())
        return out;

    // 2. Threshold: the quantile of the finite values.
    const auto k = static_cast<std::size_t>(std::floor(quantile * static_cast<double>(finite.size() - 1)));
    std::nth_element(finite.begin(), finite.begin() + static_cast<std::ptrdiff_t>(k), finite.end());
    out.threshold = finite[k];

    // 3. Largest face-connected cluster of low voxels.
    std::vector<char> seen(voxelCount, 0);
    for (VoxelId start = 0; start < mesh.voxelCount(); ++start)
    {
        const auto s = static_cast<std::size_t>(start);
        if (seen[s] || !(value[s] <= out.threshold))
            continue;
        std::vector<VoxelId> cluster{start};
        seen[s] = 1;
        for (std::size_t i = 0; i < cluster.size(); ++i)
            mesh.forEachNeighbour(cluster[i], [&](VoxelId n) {
                const auto ni = static_cast<std::size_t>(n);
                if (!seen[ni] && value[ni] <= out.threshold)
                {
                    seen[ni] = 1;
                    cluster.push_back(n);
                }
            });
        if (cluster.size() > out.cluster.size())
            out.cluster = std::move(cluster);
    }

    // 4. Barycenter, and the cluster's voxel closest to it.
    for (const VoxelId v : out.cluster)
        out.barycenter += mesh.voxelCenter(v);
    out.barycenter /= static_cast<double>(out.cluster.size());
    double bestDist = std::numeric_limits<double>::infinity();
    for (const VoxelId v : out.cluster)
    {
        const double d = (mesh.voxelCenter(v) - out.barycenter).squaredNorm();
        if (d < bestDist)
        {
            bestDist = d;
            out.worst = v;
        }
    }
    const Source& src = source[static_cast<std::size_t>(out.worst)];
    out.cubifier = src.cubifier;
    out.hex = src.hex;
    out.heuristic = value[static_cast<std::size_t>(out.worst)];

    // 5. Its dual region and node.
    out.dual = &cutter.dualRegionOf(out.worst);
    out.node = cutter.node(*out.dual);

    // 6. The dual region's voxel nearest to the midpoint.
    const VoxelMesh::Vec3 middle = 0.5 * (mesh.voxelCenter(out.worst) + mesh.cornerPosition(out.node));
    bestDist = std::numeric_limits<double>::infinity();
    for (const VoxelId v : out.dual->voxels())
    {
        const double d = (mesh.voxelCenter(v) - middle).squaredNorm();
        if (d < bestDist)
        {
            bestDist = d;
            out.seed = v;
        }
    }

    // 7. Axes: the separating one first.
    const VoxelMesh::Vec3 delta = (mesh.cornerPosition(out.node) - mesh.voxelCenter(out.worst)).cwiseAbs();
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
        if (cutter.canCut(out.seed, a))
            out.axes.push_back(a);
    std::stable_sort(out.axes.begin(), out.axes.end(), [&](Axis a, Axis b) {
        return delta[static_cast<int>(a)] > delta[static_cast<int>(b)];
    });
    return out;
}
