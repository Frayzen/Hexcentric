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

double smoothedAt(const VoxelMesh &mesh, const CutHeuristic &heuristic, VoxelId v) {
  const Index3 &ijk = mesh.position(v);
  double sum = 0.0, weights = 0.0;
  for (Index dz = -1; dz <= 1; ++dz)
    for (Index dy = -1; dy <= 1; ++dy)
      for (Index dx = -1; dx <= 1; ++dx) {
        const Index3 offset(dx, dy, dz);
        const VoxelId n = mesh.voxelAt(ijk + offset);
        if (n == EMPTY_VOXEL || heuristic.primary[n] != heuristic.primary[v] ||
            std::isnan(heuristic.boundedScaledJacobian[n]))
          continue;
        const double w = smoothingWeight(offset);
        sum += w * heuristic.boundedScaledJacobian[n];
        weights += w;
      }
  return sum / weights; // the voxel itself always counts
}

VoxelId lowestSmoothed(const CutHeuristic &heuristic) {
  VoxelId lowest = EMPTY_VOXEL;
  for (VoxelId v = 0; v < static_cast<VoxelId>(heuristic.smoothed.size()); ++v)
    if (!std::isnan(heuristic.smoothed[v]) &&
        (lowest == EMPTY_VOXEL || heuristic.smoothed[v] < heuristic.smoothed[lowest]))
      lowest = v;
  return lowest;
}

/// Grows from `start` inside its primary region, always taking the
/// neighbour with the lowest smoothed value, up to and including the first
/// voxel of another dual region.
std::vector<VoxelId> growCluster(const VoxelMeshCutter &cutter, const CutHeuristic &heuristic,
                                 VoxelId start) {
  const VoxelMesh &mesh = cutter.mesh();
  const MeshRegion *startDual = &cutter.dualRegionOf(start);
  using Entry = std::pair<double, VoxelId>; // ties: lowest id
  std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> frontier;
  PerVoxel<char> queued(mesh, 0);
  frontier.push({heuristic.smoothed[start], start});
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
          std::isnan(heuristic.smoothed[n]))
        return;
      queued[n] = 1;
      frontier.push({heuristic.smoothed[n], n});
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
CutPlan::AxisCut halfwayCut(const VoxelMeshCutter &cutter, const SharedFace &face,
                            const Vec3 &point, Axis axis, bool &found) {
  const VoxelMesh &mesh = cutter.mesh();
  const int a = axisIndex(axis);
  // Both walks start from the face's voxel: the axis is not the face's
  // normal, so A is in the middle of that voxel along it.
  const VoxelId up = face.voxel, down = face.voxel;
  // Positions along the axis in cells: cell L spans [L, L + 1].
  const double at = (point[a] - mesh.origin()[a]) / mesh.voxelSize()[a];

  CutPlan::AxisCut best;
  best.axis = axis;
  double bestDistance = -1.0;
  std::vector<VoxelId> bestWalk;
  for (const int dir : {+1, -1}) {
    const std::vector<VoxelId> walk = linkedWalk(cutter, dir > 0 ? up : down, axis, dir);
    const Index last = mesh.position(walk.back())[a];
    const double boundary = static_cast<double>(dir > 0 ? last + 1 : last);
    const double distance = std::abs(boundary - at);
    if (distance > bestDistance) {
      bestDistance = distance;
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
  const Index last = mesh.position(bestWalk.back())[a];
  const double boundary = static_cast<double>(best.direction > 0 ? last + 1 : last);
  const double halfway = (at + boundary) / 2.0;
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
  best.cut = {bestWalk[static_cast<std::size_t>(std::abs(cutLayer - first))], axis};
  return best;
}

} // namespace

double smoothingWeight(const Index3 &offset) {
  const auto nonzero = (offset != 0).count();
  return nonzero <= 1 ? 1.0 : std::pow(0.5, static_cast<double>(nonzero - 1));
}

CutHeuristic computeCutHeuristic(const VoxelMeshCutter &cutter,
                                 const std::vector<Cubifier> &cubifiers) {
  const VoxelMesh &mesh = cutter.mesh();
  CutHeuristic heuristic{PerVoxel<std::int32_t>(mesh, -1), PerVoxel<double>(mesh, noValue),
                         PerVoxel<double>(mesh, noValue), PerVoxel<double>(mesh, noValue)};

  const VoxelField<std::int32_t> primaryField = cutter.primaryRegionField();
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    heuristic.primary[v] = primaryField(mesh.position(v));

  for (const Cubifier &cubifier : cubifiers)
    for (std::size_t hex = 0; hex < cubifier.hexes().size(); ++hex)
      heuristic.scaledJacobian[cubifier.hexVoxels()[hex]] = cubifier.scaledJacobians()[hex];

  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (!std::isnan(heuristic.scaledJacobian[v]))
      heuristic.boundedScaledJacobian[v] =
          onRegionBoundary(mesh, heuristic.primary, v) ? 1.0 : heuristic.scaledJacobian[v];

  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (!std::isnan(heuristic.boundedScaledJacobian[v]))
      heuristic.smoothed[v] = smoothedAt(mesh, heuristic, v);
  return heuristic;
}

CutPlan planNextCut(const VoxelMeshCutter &cutter, const CutHeuristic &heuristic) {
  const VoxelMesh &mesh = cutter.mesh();

  CutPlan plan;
  plan.start = lowestSmoothed(heuristic);
  if (plan.start == EMPTY_VOXEL)
    return plan;
  plan.primary = heuristic.primary[plan.start];
  plan.regionVoxels = cutter.primaryRegions()[static_cast<std::size_t>(plan.primary)].region->size();
  plan.startDual = &cutter.dualRegionOf(plan.start);
  plan.cluster = growCluster(cutter, heuristic, plan.start);
  const MeshRegion *last = &cutter.dualRegionOf(plan.cluster.back());
  if (last != plan.startDual)
    plan.otherDual = last;

  std::tie(plan.lo, plan.hi) = mesh.bounds(plan.cluster);
  const Index3 size = plan.hi - plan.lo;
  std::stable_sort(plan.axes.begin(), plan.axes.end(), [&](Axis a, Axis b) {
    return size[axisIndex(a)] > size[axisIndex(b)];
  });
  plan.barycenter = barycenterOf(mesh, plan.cluster);
  if (!plan.otherDual)
    return plan;

  const SharedFace face =
      nearestSharedFace(cutter, *plan.startDual, *plan.otherDual, plan.barycenter);
  if (face.voxel == EMPTY_VOXEL)
    return plan;
  plan.projection = face.center;
  plan.separatingAxis = face.axis;
  plan.axes.erase(std::remove(plan.axes.begin(), plan.axes.end(), face.axis), plan.axes.end());
  for (const Axis axis : plan.axes) {
    bool found = false;
    const CutPlan::AxisCut cut = halfwayCut(cutter, face, plan.projection, axis, found);
    if (found)
      plan.cuts.push_back(cut);
  }
  return plan;
}
