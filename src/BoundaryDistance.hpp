#pragma once

#include "VoxelField.hpp"
#include "VoxelMesh.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <queue>
#include <vector>

/// Per voxel and direction: how many filled voxels follow it in a straight
/// line before the mesh's boundary (an empty cell or the grid's edge).
/// Index 2 * axis + (dir > 0), as in VoxelMeshCutter::cutFaces. Empty cells
/// get 0.
using BoundaryDistances = VoxelField<std::array<std::int32_t, 6>>;

/// Along the grid line through `cell` parallel to `axis`: for each filled
/// cell, the filled cells behind it (-axis) and ahead of it (+axis) before an
/// empty cell or the grid's edge.
inline void countFilledRunsAlong(const VoxelMesh& mesh, VoxelMesh::Index3 cell, int axis,
                                 BoundaryDistances& out)
{
    const VoxelMesh::Index length = mesh.dims()[axis];
    std::int32_t run = 0;
    for (VoxelMesh::Index i = 0; i < length; ++i)
    {
        cell[axis] = i;
        if (mesh.isEmpty(cell))
            run = 0;
        else
            out(cell)[2 * axis] = run++;
    }
    run = 0;
    for (VoxelMesh::Index i = length - 1; i >= 0; --i)
    {
        cell[axis] = i;
        if (mesh.isEmpty(cell))
            run = 0;
        else
            out(cell)[2 * axis + 1] = run++;
    }
}

/// Boundary distances of every voxel, one sweep per grid line.
inline BoundaryDistances boundaryDistances(const VoxelMesh& mesh)
{
    BoundaryDistances out(mesh, std::array<std::int32_t, 6>{});
    const VoxelMesh::Index3 dims = mesh.dims();
    for (int axis = 0; axis < 3; ++axis)
    {
        const int first = (axis + 1) % 3, second = (axis + 2) % 3;
        for (VoxelMesh::Index j = 0; j < dims[first]; ++j)
            for (VoxelMesh::Index k = 0; k < dims[second]; ++k)
            {
                VoxelMesh::Index3 lineStart = VoxelMesh::Index3::Zero();
                lineStart[first] = j;
                lineStart[second] = k;
                countFilledRunsAlong(mesh, lineStart, axis, out);
            }
    }
    return out;
}

/// Depth of a voxel: the sum over the 3 axes of the distance to the nearest
/// boundary along that axis, min(d-, d+) + 1, where d- and d+ are its
/// boundaryDistances() on that axis. A voxel with an empty neighbour on both
/// sides of every axis has depth 3.
inline std::int32_t boundaryDepth(const std::array<std::int32_t, 6>& d)
{
    return std::min(d[0], d[1]) + std::min(d[2], d[3]) + std::min(d[4], d[5]) + 3;
}

/// Per voxel: the Manhattan distance to the nearest empty cell or the
/// grid's edge, 1 for a voxel with a missing face neighbour. Empty cells get 0.
/// A shortest staircase path to the nearest empty cell only crosses filled
/// cells, so a breadth-first search through face neighbours is exact.
inline VoxelField<std::int32_t> manhattanBoundaryDistances(const VoxelMesh& mesh)
{
    VoxelField<std::int32_t> distance(mesh, 0);
    std::queue<VoxelId> pending;
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
        if (mesh.neighbours(v).size() < 6)
        {
            distance(mesh.position(v)) = 1;
            pending.push(v);
        }
    while (!pending.empty())
    {
        const VoxelId v = pending.front();
        pending.pop();
        const std::int32_t next = distance(mesh.position(v)) + 1;
        mesh.forEachNeighbour(v, [&](VoxelId n) {
            std::int32_t& d = distance(mesh.position(n));
            if (d == 0)
            {
                d = next;
                pending.push(n);
            }
        });
    }
    return distance;
}

/// How good a voxel is as the first-cut center: its boundaryDepth() times
/// its manhattanBoundaryDistances() value.
inline std::int64_t firstCutScore(const std::array<std::int32_t, 6>& axisDistances,
                                  std::int32_t manhattanDistance)
{
    return static_cast<std::int64_t>(boundaryDepth(axisDistances)) * manhattanDistance;
}

/// Counts filled voxels in boxes of the grid in constant time (3D prefix
/// sums).
class FilledCounter
{
public:
    explicit FilledCounter(const VoxelMesh& mesh)
        : n_(mesh.dims()), sum_(static_cast<std::size_t>((n_ + 1).prod()), 0)
    {
        for (VoxelMesh::Index i = 1; i <= n_[0]; ++i)
            for (VoxelMesh::Index j = 1; j <= n_[1]; ++j)
                for (VoxelMesh::Index k = 1; k <= n_[2]; ++k)
                    at(i, j, k) = (mesh.isEmpty(i - 1, j - 1, k - 1) ? 0 : 1) + at(i - 1, j, k) +
                                  at(i, j - 1, k) + at(i, j, k - 1) - at(i - 1, j - 1, k) -
                                  at(i - 1, j, k - 1) - at(i, j - 1, k - 1) + at(i - 1, j - 1, k - 1);
    }

    /// Filled voxels in cells [lo, hi) (empty box if any hi <= lo).
    std::int64_t count(const VoxelMesh::Index3& lo, const VoxelMesh::Index3& hi) const
    {
        if ((hi <= lo).any())
            return 0;
        return at(hi[0], hi[1], hi[2]) - at(lo[0], hi[1], hi[2]) - at(hi[0], lo[1], hi[2]) -
               at(hi[0], hi[1], lo[2]) + at(lo[0], lo[1], hi[2]) + at(lo[0], hi[1], lo[2]) +
               at(hi[0], lo[1], lo[2]) - at(lo[0], lo[1], lo[2]);
    }

    /// Whether the three planes cutting after cell `ijk` (between layers
    /// ijk[a] and ijk[a] + 1 on each axis, as VoxelMeshCutter::cut does) leave
    /// filled voxels in all 8 octants.
    bool fillsEveryOctant(const VoxelMesh::Index3& ijk) const
    {
        for (int o = 0; o < 8; ++o)
        {
            VoxelMesh::Index3 lo, hi;
            for (int a = 0; a < 3; ++a)
            {
                const bool high = (o >> a) & 1;
                lo[a] = high ? ijk[a] + 1 : 0;
                hi[a] = high ? n_[a] : ijk[a] + 1;
            }
            if (count(lo, hi) == 0)
                return false;
        }
        return true;
    }

private:
    std::int64_t& at(VoxelMesh::Index i, VoxelMesh::Index j, VoxelMesh::Index k)
    {
        return sum_[static_cast<std::size_t>(i + (n_[0] + 1) * (j + (n_[1] + 1) * k))];
    }
    std::int64_t at(VoxelMesh::Index i, VoxelMesh::Index j, VoxelMesh::Index k) const
    {
        return sum_[static_cast<std::size_t>(i + (n_[0] + 1) * (j + (n_[1] + 1) * k))];
    }

    VoxelMesh::Index3 n_;
    std::vector<std::int64_t> sum_;
};

/// The voxel with the largest firstCutScore() among those whose three cut
/// planes leave filled voxels in all 8 octants (FilledCounter::
/// fillsEveryOctant), so that the first cut along X, Y and Z can close a box
/// of 8 dual regions. If no voxel qualifies, the best voxel overall. Ties
/// go to the first voxel in grid order, i outermost, then j, then k.
/// EMPTY_VOXEL for an empty mesh.
inline VoxelId deepestVoxel(const VoxelMesh& mesh)
{
    const BoundaryDistances dist = boundaryDistances(mesh);
    const VoxelField<std::int32_t> manhattan = manhattanBoundaryDistances(mesh);
    const FilledCounter filled(mesh);
    VoxelId best = EMPTY_VOXEL, fallback = EMPTY_VOXEL;
    std::int64_t bestScore = -1, fallbackScore = -1;
    for (VoxelMesh::Index i = 0; i < mesh.nx(); ++i)
        for (VoxelMesh::Index j = 0; j < mesh.ny(); ++j)
            for (VoxelMesh::Index k = 0; k < mesh.nz(); ++k)
            {
                const VoxelId v = mesh.id(i, j, k);
                if (v == EMPTY_VOXEL)
                    continue;
                const std::int64_t score = firstCutScore(dist(i, j, k), manhattan(i, j, k));
                if (score > fallbackScore)
                {
                    fallbackScore = score;
                    fallback = v;
                }
                if (score > bestScore && filled.fillsEveryOctant(VoxelMesh::Index3(i, j, k)))
                {
                    bestScore = score;
                    best = v;
                }
            }
    return best != EMPTY_VOXEL ? best : fallback;
}
