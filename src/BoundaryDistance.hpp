#pragma once

#include "VoxelField.hpp"
#include "VoxelMesh.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

/// Per voxel and direction: how many filled voxels follow it in a straight
/// line before the mesh's boundary (an empty cell or the grid's edge).
/// Index 2 * axis + (dir > 0), as in VoxelMeshCutter::cutFaces. Empty cells
/// get 0.
using BoundaryDistances = VoxelField<std::array<std::int32_t, 6>>;

/// Along the grid line through `cell` parallel to `axis`: for each filled
/// cell, the filled cells behind it (-axis) and ahead of it (+axis) before an
/// empty cell or the grid's edge.
inline void countFilledRunsAlong(const VoxelMesh &mesh, VoxelMesh::Index3 cell, int axis,
                                 BoundaryDistances &out) {
  const VoxelMesh::Index length = mesh.dims()[axis];
  std::int32_t run = 0;
  for (VoxelMesh::Index i = 0; i < length; ++i) {
    cell[axis] = i;
    if (mesh.isEmpty(cell))
      run = 0;
    else
      out(cell)[2 * axis] = run++;
  }
  run = 0;
  for (VoxelMesh::Index i = length - 1; i >= 0; --i) {
    cell[axis] = i;
    if (mesh.isEmpty(cell))
      run = 0;
    else
      out(cell)[2 * axis + 1] = run++;
  }
}

/// Boundary distances of every voxel, one sweep per grid line.
inline BoundaryDistances boundaryDistances(const VoxelMesh &mesh) {
  BoundaryDistances out(mesh, std::array<std::int32_t, 6>{});
  const VoxelMesh::Index3 dims = mesh.dims();
  for (int axis = 0; axis < 3; ++axis) {
    const int first = (axis + 1) % 3, second = (axis + 2) % 3;
    for (VoxelMesh::Index j = 0; j < dims[first]; ++j)
      for (VoxelMesh::Index k = 0; k < dims[second]; ++k) {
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
inline std::int32_t boundaryDepth(const std::array<std::int32_t, 6> &d) {
  return std::min(d[0], d[1]) + std::min(d[2], d[3]) + std::min(d[4], d[5]) + 3;
}

/// Per voxel: the Manhattan distance to the nearest empty cell or the
/// grid's edge, 1 for a voxel with a missing face neighbour. Empty cells get 0.
/// A shortest staircase path to the nearest empty cell only crosses filled
/// cells, so a breadth-first search through face neighbours is exact.
inline VoxelField<std::int32_t> manhattanBoundaryDistances(const VoxelMesh &mesh) {
  VoxelField<std::int32_t> distance(mesh, 0);
  std::queue<VoxelId> pending;
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (mesh.neighbours(v).size() < 6) {
      distance(mesh.position(v)) = 1;
      pending.push(v);
    }
  while (!pending.empty()) {
    const VoxelId v = pending.front();
    pending.pop();
    const std::int32_t next = distance(mesh.position(v)) + 1;
    mesh.forEachNeighbour(v, [&](VoxelId n) {
      std::int32_t &d = distance(mesh.position(n));
      if (d == 0) {
        d = next;
        pending.push(n);
      }
    });
  }
  return distance;
}

/// Counts filled voxels in boxes of the grid in constant time (3D prefix
/// sums).
class FilledCounter {
public:
  explicit FilledCounter(const VoxelMesh &mesh)
      : n_(mesh.dims()), sum_(static_cast<std::size_t>((n_ + 1).prod()), 0) {
    for (VoxelMesh::Index i = 1; i <= n_[0]; ++i)
      for (VoxelMesh::Index j = 1; j <= n_[1]; ++j)
        for (VoxelMesh::Index k = 1; k <= n_[2]; ++k)
          at(i, j, k) = (mesh.isEmpty(i - 1, j - 1, k - 1) ? 0 : 1) + at(i - 1, j, k) +
                        at(i, j - 1, k) + at(i, j, k - 1) - at(i - 1, j - 1, k) -
                        at(i - 1, j, k - 1) - at(i, j - 1, k - 1) + at(i - 1, j - 1, k - 1);
  }

  /// Filled voxels in cells [lo, hi) (empty box if any hi <= lo).
  std::int64_t count(const VoxelMesh::Index3 &lo, const VoxelMesh::Index3 &hi) const {
    if ((hi <= lo).any())
      return 0;
    return at(hi[0], hi[1], hi[2]) - at(lo[0], hi[1], hi[2]) - at(hi[0], lo[1], hi[2]) -
           at(hi[0], hi[1], lo[2]) + at(lo[0], lo[1], hi[2]) + at(lo[0], hi[1], lo[2]) +
           at(hi[0], lo[1], lo[2]) - at(lo[0], lo[1], lo[2]);
  }

  /// Whether the three planes cutting after cell `ijk` (between layers
  /// ijk[a] and ijk[a] + 1 on each axis, as VoxelMeshCutter::cut does) leave
  /// filled voxels in all 8 octants.
  bool fillsEveryOctant(const VoxelMesh::Index3 &ijk) const {
    for (int o = 0; o < 8; ++o) {
      VoxelMesh::Index3 lo, hi;
      for (int a = 0; a < 3; ++a) {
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
  std::int64_t &at(VoxelMesh::Index i, VoxelMesh::Index j, VoxelMesh::Index k) {
    return sum_[static_cast<std::size_t>(i + (n_[0] + 1) * (j + (n_[1] + 1) * k))];
  }
  std::int64_t at(VoxelMesh::Index i, VoxelMesh::Index j, VoxelMesh::Index k) const {
    return sum_[static_cast<std::size_t>(i + (n_[0] + 1) * (j + (n_[1] + 1) * k))];
  }

  VoxelMesh::Index3 n_;
  std::vector<std::int64_t> sum_;
};

/// The voxel with the largest manhattanBoundaryDistances() value among those
/// whose three cut planes leave filled voxels in all 8 octants
/// (FilledCounter::fillsEveryOctant), so that the first cut along X, Y and Z
/// can close a box of 8 dual regions. If no voxel qualifies, the deepest
/// voxel overall. Ties go to the largest boundaryDepth() (the most central),
/// then to the first voxel in grid order, i outermost, then j, then k.
/// EMPTY_VOXEL for an empty mesh.
inline VoxelId deepestVoxel(const VoxelMesh &mesh) {
  const VoxelField<std::int32_t> manhattan = manhattanBoundaryDistances(mesh);
  const BoundaryDistances axisDistances = boundaryDistances(mesh);
  const FilledCounter filled(mesh);
  using Depth = std::pair<std::int32_t, std::int32_t>; // Manhattan, then along the axes
  VoxelId best = EMPTY_VOXEL, fallback = EMPTY_VOXEL;
  Depth bestDepth{-1, -1}, fallbackDepth{-1, -1};
  for (VoxelMesh::Index i = 0; i < mesh.nx(); ++i)
    for (VoxelMesh::Index j = 0; j < mesh.ny(); ++j)
      for (VoxelMesh::Index k = 0; k < mesh.nz(); ++k) {
        const VoxelId v = mesh.id(i, j, k);
        if (v == EMPTY_VOXEL)
          continue;
        const Depth depth{manhattan(i, j, k), boundaryDepth(axisDistances(i, j, k))};
        if (depth > fallbackDepth) {
          fallbackDepth = depth;
          fallback = v;
        }
        if (depth > bestDepth && filled.fillsEveryOctant(VoxelMesh::Index3(i, j, k))) {
          bestDepth = depth;
          best = v;
        }
      }
  return best != EMPTY_VOXEL ? best : fallback;
}

/// An axis-aligned box of grid cells [lo, hi).
struct CellBox {
  VoxelMesh::Index3 lo = VoxelMesh::Index3::Zero();
  VoxelMesh::Index3 hi = VoxelMesh::Index3::Zero();

  VoxelMesh::Index3 size() const { return hi - lo; }
  VoxelMesh::Index volume() const { return size().prod(); }
};

/// The largest axis-aligned box whose cells are all filled (most cells; ties:
/// the first found, by top layer k, then lowest i, highest i, then j). Empty
/// for an empty mesh.
///
/// For each top layer k, height(i, j) is the number of filled cells in a
/// column ending at k. For each range [i0, i1] of i, the box's height over j
/// is the smallest height in the range, and the best range of j is the
/// largest rectangle under that histogram (one pass with a stack).
/// O(nx^2 ny nz).
inline CellBox largestFilledBox(const VoxelMesh &mesh) {
  using Index = VoxelMesh::Index;
  using Index3 = VoxelMesh::Index3;
  const Index nx = mesh.nx(), ny = mesh.ny(), nz = mesh.nz();
  std::vector<Index> height(static_cast<std::size_t>(nx * ny), 0);
  std::vector<Index> lowest(static_cast<std::size_t>(ny));
  std::vector<Index> stack;
  CellBox best;
  Index bestVolume = 0;

  for (Index k = 0; k < nz; ++k) {
    for (Index j = 0; j < ny; ++j)
      for (Index i = 0; i < nx; ++i) {
        Index &h = height[static_cast<std::size_t>(i + nx * j)];
        h = mesh.isEmpty(i, j, k) ? 0 : h + 1;
      }
    for (Index i0 = 0; i0 < nx; ++i0) {
      std::fill(lowest.begin(), lowest.end(), std::numeric_limits<Index>::max());
      for (Index i1 = i0; i1 < nx; ++i1) {
        bool anyFilled = false;
        for (Index j = 0; j < ny; ++j) {
          Index &m = lowest[static_cast<std::size_t>(j)];
          m = std::min(m, height[static_cast<std::size_t>(i1 + nx * j)]);
          anyFilled |= m > 0;
        }
        if (!anyFilled)
          break; // a wider range of i only gets lower
        stack.clear();
        for (Index j = 0; j <= ny; ++j) {
          const Index h = j < ny ? lowest[static_cast<std::size_t>(j)] : 0;
          while (!stack.empty() && lowest[static_cast<std::size_t>(stack.back())] >= h) {
            const Index top = lowest[static_cast<std::size_t>(stack.back())];
            stack.pop_back();
            const Index left = stack.empty() ? 0 : stack.back() + 1;
            const Index volume = top * (j - left) * (i1 - i0 + 1);
            if (volume > bestVolume) {
              bestVolume = volume;
              best.lo = Index3(i0, left, k - top + 1);
              best.hi = Index3(i1 + 1, j, k + 1);
            }
          }
          stack.push_back(j);
        }
      }
    }
  }
  return best;
}

/// The voxel at the middle of largestFilledBox(): on each axis, the cell just
/// before the box's middle plane (the middle cell for an odd size), so that a
/// cut through it (VoxelMeshCutter::cut, between it and the next cell) splits
/// the box in two halves. EMPTY_VOXEL for an empty mesh.
inline VoxelId largestBoxCenter(const VoxelMesh &mesh) {
  const CellBox box = largestFilledBox(mesh);
  if (box.volume() == 0)
    return EMPTY_VOXEL;
  return mesh.id(VoxelMesh::Index3(box.lo + (box.size() - VoxelMesh::Index3::Ones()) / 2));
}
