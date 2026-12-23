#include "CutPlanner.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>

namespace {

using Index = VoxelMesh::Index;
using Index3 = VoxelMesh::Index3;
using Vec3 = VoxelMesh::Vec3;

constexpr double noValue = std::numeric_limits<double>::quiet_NaN();

/// Whether a face neighbour of `v` is empty, outside the grid or in another
/// primary region.
bool onRegionBoundary(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primary, VoxelId v) {
  for (const Axis axis : allAxes)
    for (const int dir : {-1, +1}) {
      const VoxelId n = mesh.neighbour(v, axis, dir);
      if (n == EMPTY_VOXEL || primary[n] != primary[v])
        return true;
    }
  return false;
}

/// Per voxel with a value, the mean of its value and its face neighbours'
/// that have one; NaN elsewhere.
PerVoxel<double> smoothed(const VoxelMesh &mesh, const PerVoxel<double> &value) {
  PerVoxel<double> result(mesh, std::numeric_limits<double>::quiet_NaN());
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v) {
    if (std::isnan(value[v]))
      continue;
    double sum = value[v];
    int count = 1;
    mesh.forEachNeighbour(v, [&](VoxelId n) {
      if (!std::isnan(value[n])) {
        sum += value[n];
        ++count;
      }
    });
    result[v] = sum / count;
  }
  return result;
}


/// Grows from `start` inside its primary region, always taking the
/// neighbour with the lowest smoothedHeuristic, up to and including the first
/// voxel of another dual region.
std::vector<VoxelId> growCluster(const VoxelMeshCutter &cutter, const CutHeuristic &heuristic,
                                 VoxelId start) {
  const VoxelMesh &mesh = cutter.mesh();
  const MeshRegion *startDual = &cutter.dualRegionOf(start);
  using Entry = std::pair<double, VoxelId>; // ties: lowest id
  std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> frontier;
  PerVoxel<char> queued(mesh, 0);
  frontier.push({heuristic.smoothedHeuristic[start], start});
  queued[start] = 1;

  std::vector<VoxelId> cluster;
  while (!frontier.empty()) {
    const VoxelId v = frontier.top().second;
    frontier.pop();
    cluster.push_back(v);
    if (&cutter.dualRegionOf(v) != startDual)
      break;
    mesh.forEachNeighbour(v, [&](VoxelId n) {
      if (queued[n] || heuristic.primary[n] != heuristic.primary[start] ||
          std::isnan(heuristic.smoothedHeuristic[n]))
        return;
      queued[n] = 1;
      frontier.push({heuristic.smoothedHeuristic[n], n});
    });
  }
  return cluster;
}

Vec3 barycenterOf(const VoxelMesh &mesh, const std::vector<VoxelId> &voxels) {
  Vec3 sum = Vec3::Zero();
  for (const VoxelId v : voxels)
    sum += mesh.voxelCenter(v);
  return sum / static_cast<double>(voxels.size());
}

/// The face between a voxel of `from` and a face neighbour in `to` whose
/// center is nearest to `point`: the voxel on `from`'s side, the face's axis
/// and its center. voxel is EMPTY_VOXEL if the regions share no face.
struct SharedFace {
  VoxelId voxel = EMPTY_VOXEL;
  Axis axis = Axis::X;
  int dir = 1;
  Vec3 center = Vec3::Zero();
};

SharedFace nearestSharedFace(const VoxelMeshCutter &cutter, const MeshRegion &from,
                             const MeshRegion &to, const Vec3 &point) {
  const VoxelMesh &mesh = cutter.mesh();
  SharedFace best;
  double bestDistance = std::numeric_limits<double>::infinity();
  for (const VoxelId v : from.voxels())
    for (const Axis axis : allAxes)
      for (const int dir : {-1, +1}) {
        const VoxelId n = mesh.neighbour(v, axis, dir);
        if (n == EMPTY_VOXEL || &cutter.dualRegionOf(n) != &to)
          continue;
        const Vec3 center = (mesh.voxelCenter(v) + mesh.voxelCenter(n)) / 2.0;
        const double distance = (center - point).squaredNorm();
        if (distance < bestDistance) {
          bestDistance = distance;
          best = {v, axis, dir, center};
        }
      }
  return best;
}

/// The voxels from `start` along `dir` * axis, as long as each is still
/// linked to the next: `start` first.
std::vector<VoxelId> linkedWalk(const VoxelMeshCutter &cutter, VoxelId start, Axis axis, int dir) {
  std::vector<VoxelId> walk{start};
  while (cutter.isLinked(walk.back(), axis, dir))
    walk.push_back(cutter.mesh().neighbour(walk.back(), axis, dir));
  return walk;
}

/// The cut along `axis` halfway between the projection `point` (in the
/// middle of the face of `face`) and the furthest boundary. `found` is false
/// when neither side has a link to cut.
CutPlan::AxisCut halfwayCut(const VoxelMeshCutter &cutter, const SharedFace &face, const Vec3 &point,
                          Axis axis, bool &found) {
  const VoxelMesh &mesh = cutter.mesh();
  const int a = axisIndex(axis);
  // Both walks start from the face's voxel. Along the face's normal (the
  // separating axis), A is on the voxel's side, and the walk across the face
  // stops at once: the link there is cut.
  // Positions along the axis in cells: cell L spans [L, L + 1].
  const double at = (point[a] - mesh.origin()[a]) / mesh.voxelSize()[a];

  CutPlan::AxisCut best;
  best.axis = axis;
  double bestDistance = -1.0;
  double bestBoundary = 0.0;
  std::vector<VoxelId> bestWalk;
  for (const int dir : {+1, -1}) {
    const std::vector<VoxelId> walk = linkedWalk(cutter, face.voxel, axis, dir);
    const Index last = mesh.position(walk.back())[a];
    const double boundary = static_cast<double>(dir > 0 ? last + 1 : last);
    const double distance = std::abs(boundary - at);
    if (distance > bestDistance) {
      bestDistance = distance;
      bestBoundary = boundary;
      best.direction = dir;
      best.reach = static_cast<Index>(walk.size()) - 1;
      best.boundary = mesh.voxelCenter(walk.back());
      best.boundary[a] += 0.5 * dir * mesh.voxelSize()[a];
      bestWalk = walk;
    }
  }
  found = best.reach > 0;
  if (!found)
    return best;

  // The grid plane q (between cells q - 1 and q) nearest to halfway; a cut
  // after cell q - 1, which must be a link of the walk.
  const double halfway = (at + bestBoundary) / 2.0;
  const auto nearerProjection = [&](double x) {
    const double lower = std::floor(x), upper = std::ceil(x);
    if (x - lower != upper - x)
      return x - lower < upper - x ? lower : upper;
    return std::abs(lower - at) <= std::abs(upper - at) ? lower : upper;
  };
  const auto plane = static_cast<Index>(nearerProjection(halfway));
  // Links of the walk: after layers [first, first + reach - 1] going up, or
  // [first - reach, first - 1] going down.
  const Index first = mesh.position(bestWalk.front())[a];
  const Index lowestCut = best.direction > 0 ? first : first - best.reach;
  const Index highestCut = lowestCut + best.reach - 1;
  const Index cutLayer = std::clamp(plane - 1, lowestCut, highestCut);
  // The seed is the walk's voxel on layer cutLayer.
  best.halfway = {bestWalk[static_cast<std::size_t>(std::abs(cutLayer - first))], axis};
  return best;
}

/// Maps the values to [0, 1]: (value - min) / (max - min), or 1 if all are equal.
void normalizeMinMax(PerVoxel<double> &values) {
  double low = std::numeric_limits<double>::infinity();
  double high = -std::numeric_limits<double>::infinity();
  for (const double value : values)
    if (!std::isnan(value)) {
      low = std::min(low, value);
      high = std::max(high, value);
    }
  for (double &value : values)
    if (!std::isnan(value))
      value = high > low ? (value - low) / (high - low) : 1.0;
}

} // namespace

CutHeuristic computeCutHeuristic(const VoxelMeshCutter &cutter,
                                 const std::vector<Cubifier> &cubifiers) {
  const VoxelMesh &mesh = cutter.mesh();
  CutHeuristic heuristic{PerVoxel<std::int32_t>(mesh, -1), PerVoxel<double>(mesh, noValue),
                         PerVoxel<double>(mesh, noValue),   PerVoxel<double>(mesh, noValue),
                         PerVoxel<double>(mesh, noValue),   PerVoxel<double>(mesh, noValue),
                         PerVoxel<double>(mesh, noValue)};

  const VoxelField<std::int32_t> primaryField = cutter.primaryRegionField();
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    heuristic.primary[v] = primaryField(mesh.position(v));

  for (const Cubifier &cubifier : cubifiers)
    for (std::size_t hex = 0; hex < cubifier.hexes().size(); ++hex) {
      const VoxelId v = cubifier.hexVoxels()[hex];
      heuristic.jacobian[v] = cubifier.jacobians()[hex];
      heuristic.scaledJacobian[v] = cubifier.scaledJacobians()[hex];
      heuristic.normalizedDistortion[v] = cubifier.hexDistortions()[hex];
      heuristic.parametricVolume[v] = cubifier.parametricVolumes()[hex];
    }
  normalizeMinMax(heuristic.normalizedDistortion);

  for (VoxelId v = 0; v < mesh.voxelCount(); ++v) {
    if (std::isnan(heuristic.scaledJacobian[v]))
      continue;
    if (onRegionBoundary(mesh, heuristic.primary, v)) {
      heuristic.scaledJacobian[v] = 1.0;
      heuristic.normalizedDistortion[v] = 1.0;
    }
    heuristic.cutHeuristic[v] = heuristic.parametricVolume[v] *
                                (heuristic.normalizedDistortion[v] + heuristic.scaledJacobian[v]) /
                                2.0;
  }
  heuristic.smoothedHeuristic = smoothed(mesh, heuristic.cutHeuristic);
  return heuristic;
}

std::vector<VoxelId> voxelsByHeuristic(const CutHeuristic &heuristic) {
  const PerVoxel<double> &value = heuristic.smoothedHeuristic;
  std::vector<VoxelId> voxels;
  for (VoxelId v = 0; v < static_cast<VoxelId>(value.size()); ++v)
    if (!std::isnan(value[v]))
      voxels.push_back(v);
  std::stable_sort(voxels.begin(), voxels.end(),
                   [&](VoxelId a, VoxelId b) { return value[a] < value[b]; });
  return voxels;
}

CutPlan planNextCut(const VoxelMeshCutter &cutter, const CutHeuristic &heuristic) {
  const std::vector<VoxelId> voxels = voxelsByHeuristic(heuristic);
  return voxels.empty() ? CutPlan{} : planCutFrom(cutter, heuristic, voxels.front());
}

CutPlan planCutFrom(const VoxelMeshCutter &cutter, const CutHeuristic &heuristic, VoxelId start) {
  const VoxelMesh &mesh = cutter.mesh();

  CutPlan plan;
  plan.start = start;
  plan.primary = heuristic.primary[plan.start];
  plan.regionVoxels = cutter.primaryRegions()[static_cast<std::size_t>(plan.primary)].region->size();
  plan.startDual = &cutter.dualRegionOf(plan.start);
  plan.cluster = growCluster(cutter, heuristic, plan.start);
  const MeshRegion *last = &cutter.dualRegionOf(plan.cluster.back());
  if (last != plan.startDual)
    plan.otherDual = last;

  std::tie(plan.lo, plan.hi) = mesh.bounds(plan.cluster);
  plan.barycenter = barycenterOf(mesh, plan.cluster);
  if (!plan.otherDual)
    return plan;

  const SharedFace face =
      nearestSharedFace(cutter, *plan.startDual, *plan.otherDual, plan.barycenter);
  if (face.voxel == EMPTY_VOXEL)
    return plan;
  plan.projection = face.center;
  plan.separatingAxis = face.axis;
  for (const Axis axis : plan.axes) {
    bool found = false;
    CutPlan::AxisCut cut = halfwayCut(cutter, face, plan.projection, axis, found);
    if (!found)
      continue;
    cut.allowed = cutter.canCut(cut.halfway.seed, axis);
    plan.cuts.push_back(cut);
  }
  return plan;
}

double averageScaledJacobian(const CutHeuristic &heuristic) {
  double sum = 0.0;
  std::size_t count = 0;
  for (const double value : heuristic.scaledJacobian)
    if (!std::isnan(value)) {
      sum += value;
      ++count;
    }
  return count > 0 ? sum / static_cast<double>(count) : noValue;
}
