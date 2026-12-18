#include "CutFinder.hpp"

#include "Flooder.hpp"
#include "PerVoxel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace {

using Vec3 = VoxelMesh::Vec3;

struct HexOfVoxel {
  std::size_t cubifier = 0;
  int hex = -1;
};

struct VoxelHeuristics {
  PerVoxel<double> value;
  PerVoxel<HexOfVoxel> hexOf;
  std::vector<double> finiteValues;
};

VoxelHeuristics heuristicPerVoxel(const VoxelMesh &mesh, const std::vector<Cubifier> &cubifiers) {
  VoxelHeuristics heuristics{PerVoxel<double>(mesh, std::numeric_limits<double>::infinity()),
                             PerVoxel<HexOfVoxel>(mesh),
                             {}};
  for (std::size_t c = 0; c < cubifiers.size(); ++c) {
    const std::vector<double> perHex = cubifiers[c].cutHeuristic();
    for (std::size_t hex = 0; hex < perHex.size(); ++hex) {
      const VoxelId v = cubifiers[c].hexVoxels()[hex];
      heuristics.value[v] = perHex[hex];
      heuristics.hexOf[v] = HexOfVoxel{c, static_cast<int>(hex)};
      if (std::isfinite(perHex[hex]))
        heuristics.finiteValues.push_back(perHex[hex]);
    }
  }
  return heuristics;
}

double quantileOf(std::vector<double> values, double quantile) {
  const auto k =
      static_cast<std::size_t>(std::floor(quantile * static_cast<double>(values.size() - 1)));
  std::nth_element(values.begin(), values.begin() + static_cast<std::ptrdiff_t>(k), values.end());
  return values[k];
}

/// The primary region (index of its cubifier) holding the lowest finite heuristic.
std::size_t lowestRegion(const VoxelMesh &mesh, const VoxelHeuristics &heuristics) {
  VoxelId lowest = EMPTY_VOXEL;
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (heuristics.hexOf[v].hex >= 0 && std::isfinite(heuristics.value[v]) &&
        (lowest == EMPTY_VOXEL || heuristics.value[v] < heuristics.value[lowest]))
      lowest = v;
  return heuristics.hexOf[lowest].cubifier;
}

std::vector<double> finiteValuesIn(const VoxelMesh &mesh, const VoxelHeuristics &heuristics,
                                   std::size_t region) {
  std::vector<double> values;
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (heuristics.hexOf[v].hex >= 0 && heuristics.hexOf[v].cubifier == region &&
        std::isfinite(heuristics.value[v]))
      values.push_back(heuristics.value[v]);
  return values;
}

/// The largest face-connected cluster of voxels of primary region `region`
/// whose heuristic is at most `threshold` (ties: the one holding the lowest
/// voxel id).
std::vector<VoxelId> largestLowCluster(const VoxelMesh &mesh, const VoxelHeuristics &heuristics,
                                       std::size_t region, double threshold) {
  auto isLow = [&](VoxelId v) {
    return heuristics.hexOf[v].hex >= 0 && heuristics.hexOf[v].cubifier == region &&
           heuristics.value[v] <= threshold;
  };
  Flooder<VoxelMesh> flooder(mesh);
  flooder.setFilter(isLow);

  PerVoxel<char> inCluster(mesh, 0);
  std::vector<VoxelId> largest;
  for (VoxelId start = 0; start < mesh.voxelCount(); ++start) {
    if (inCluster[start] || !isLow(start))
      continue;
    const std::vector<VoxelId> &cluster = flooder.flood(start);
    for (const VoxelId v : cluster)
      inCluster[v] = 1;
    if (cluster.size() > largest.size())
      largest = cluster;
  }
  return largest;
}

Vec3 barycenterOf(const VoxelMesh &mesh, const std::vector<VoxelId> &voxels) {
  Vec3 sum = Vec3::Zero();
  for (const VoxelId v : voxels)
    sum += mesh.voxelCenter(v);
  return sum / static_cast<double>(voxels.size());
}

/// The first of `voxels` whose center is closest to `point`.
VoxelId closestVoxel(const VoxelMesh &mesh, const std::vector<VoxelId> &voxels, const Vec3 &point) {
  VoxelId closest = EMPTY_VOXEL;
  double closestDistance = std::numeric_limits<double>::infinity();
  for (const VoxelId v : voxels) {
    const double distance = (mesh.voxelCenter(v) - point).squaredNorm();
    if (distance < closestDistance) {
      closestDistance = distance;
      closest = v;
    }
  }
  return closest;
}

/// The voxel whose cell holds `point`, or EMPTY_VOXEL if that cell is empty
/// or outside the grid.
VoxelId voxelAt(const VoxelMesh &mesh, const Vec3 &point) {
  return mesh.voxelAt(mesh.worldToCell(point));
}

bool isSurfaceVoxel(const VoxelMesh &mesh, VoxelId v) { return mesh.neighbours(v).size() < 6; }

/// The surface voxel (one missing face neighbour) whose center is nearest
/// to `point`; ties: lowest id.
VoxelId nearestSurfaceVoxel(const VoxelMesh &mesh, const Vec3 &point) {
  VoxelId nearest = EMPTY_VOXEL;
  double nearestDistance = std::numeric_limits<double>::infinity();
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (isSurfaceVoxel(mesh, v)) {
      const double distance = (mesh.voxelCenter(v) - point).squaredNorm();
      if (distance < nearestDistance) {
        nearestDistance = distance;
        nearest = v;
      }
    }
  return nearest;
}

/// Walks the surface voxels from `start`, ring by ring through any touching
/// surface voxel (faces, edges or corners), and returns the first ring's
/// voxel nearest to `point` where a cut along `axis` is allowed;
/// EMPTY_VOXEL if the walk finds none.
VoxelId nearestAllowedOnSurface(const VoxelMeshCutter &cutter, VoxelId start, const Vec3 &point,
                                Axis axis) {
  const VoxelMesh &mesh = cutter.mesh();
  PerVoxel<char> visited(mesh, 0);
  std::vector<VoxelId> ring{start};
  visited[start] = 1;
  while (!ring.empty()) {
    VoxelId nearest = EMPTY_VOXEL;
    double nearestDistance = std::numeric_limits<double>::infinity();
    for (const VoxelId v : ring)
      if (cutter.canCut(v, axis)) {
        const double distance = (mesh.voxelCenter(v) - point).squaredNorm();
        if (distance < nearestDistance || (distance == nearestDistance && v < nearest)) {
          nearestDistance = distance;
          nearest = v;
        }
      }
    if (nearest != EMPTY_VOXEL)
      return nearest;
    std::vector<VoxelId> next;
    for (const VoxelId v : ring)
      mesh.forEachNeighbour(
          v,
          [&](VoxelId n) {
            if (!visited[n] && isSurfaceVoxel(mesh, n)) {
              visited[n] = 1;
              next.push_back(n);
            }
          },
          Connectivity::Vertex);
    ring = std::move(next);
  }
  return EMPTY_VOXEL;
}

/// Where to cut along `axis`: see CutCandidate::axisSeeds.
VoxelId axisSeed(const VoxelMeshCutter &cutter, const CutCandidate &candidate, Axis axis) {
  if (candidate.seed != EMPTY_VOXEL && cutter.canCut(candidate.seed, axis))
    return candidate.seed;
  const VoxelId start = nearestSurfaceVoxel(cutter.mesh(), candidate.barycenter);
  if (start == EMPTY_VOXEL)
    return EMPTY_VOXEL;
  return nearestAllowedOnSurface(cutter, start, candidate.barycenter, axis);
}

Vec3 hexCenterUvw(const Cubifier &cubifier, int hex) {
  Vec3 sum = Vec3::Zero();
  for (const int node : cubifier.hexes()[hex])
    sum += cubifier.parametric()[node];
  return sum / 8.0;
}

/// The cube corner of `dual` in the Cubifier's region; if `dual` is not one of
/// its corners, the node's own (u, v, w), or else `fallback`.
Vec3 nodeUvwIn(const Cubifier &cubifier, const MeshRegion *dual, const VoxelMesh::Index3 &node,
               const Vec3 &fallback) {
  const auto &duals = cubifier.cutter().primaryRegions()[cubifier.primaryIndex()].duals;
  const auto corner = std::find(duals.begin(), duals.end(), dual);
  if (corner != duals.end())
    return VoxelMesh::cubeCornerOffset(static_cast<int>(corner - duals.begin()))
        .cast<double>()
        .matrix();

  const auto &corners = cubifier.nodeCorners();
  const auto it =
      std::find(corners.begin(), corners.end(), cubifier.cutter().mesh().cornerIndex(node));
  return it != corners.end() ? cubifier.parametric()[static_cast<std::size_t>(it - corners.begin())]
                             : fallback;
}

Vec3 parametricBarycenter(const std::vector<VoxelId> &cluster, const PerVoxel<HexOfVoxel> &hexOf,
                          const std::vector<Cubifier> &cubifiers, std::size_t cubifier) {
  Vec3 sum = Vec3::Zero();
  int count = 0;
  for (const VoxelId v : cluster)
    if (hexOf[v].cubifier == cubifier) {
      sum += hexCenterUvw(cubifiers[cubifier], hexOf[v].hex);
      ++count;
    }
  return sum / static_cast<double>(count);
}

Vec3 meanStretch(const std::vector<VoxelId> &cluster, const PerVoxel<HexOfVoxel> &hexOf,
                 const std::vector<Cubifier> &cubifiers) {
  Vec3 sum = Vec3::Zero();
  for (const VoxelId v : cluster)
    sum += cubifiers[hexOf[v].cubifier].mapJacobian(hexOf[v].hex).colwise().norm().transpose();
  return sum / static_cast<double>(cluster.size());
}

/// Voxel steps from `start` along `axis` and `dir` while the voxels stay
/// linked (no cut face, no boundary).
int stepsUntilCut(const VoxelMeshCutter &cutter, VoxelId start, Axis axis, int dir) {
  int steps = 0;
  for (VoxelId v = start; cutter.isLinked(v, axis, dir); v = cutter.mesh().neighbour(v, axis, dir))
    ++steps;
  return steps;
}

std::vector<Axis> rankAxes(const VoxelMeshCutter &cutter, const CutCandidate &candidate,
                           AxisRule rule) {
  std::vector<Axis> axes;
  for (const Axis axis : allAxes)
    if (candidate.axisSeeds[axisIndex(axis)] != EMPTY_VOXEL)
      axes.push_back(axis);

  const Vec3 separation = (candidate.nodeUvw - candidate.clusterUvw).cwiseAbs();
  const Vec3 offCenter = (candidate.worstUvw.array() - 0.5).abs().matrix();
  std::stable_sort(axes.begin(), axes.end(), [&](Axis first, Axis second) {
    const int a = axisIndex(first), b = axisIndex(second);
    switch (rule) {
    case AxisRule::ClusterThinnest:
      return candidate.clusterSize[a] < candidate.clusterSize[b];
    case AxisRule::CenterDistance:
      return offCenter[a] > offCenter[b];
    case AxisRule::Distortion:
      return candidate.stretch[a] < candidate.stretch[b];
    case AxisRule::MaxReach:
      return candidate.maxReach[a] > candidate.maxReach[b];
    case AxisRule::MinReach:
      return candidate.maxReach[a] < candidate.maxReach[b];
    case AxisRule::SumReach:
      return candidate.sumReach[a] > candidate.sumReach[b];
    case AxisRule::MulReach:
      return candidate.mulReach[a] > candidate.mulReach[b];
    case AxisRule::ParametricSeparation:
      break;
    }
    return separation[a] > separation[b];
  });
  return axes;
}

} // namespace

CutCandidate findCutCandidate(const VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                              double quantile, AxisRule rule) {
  if (!(quantile >= 0.0 && quantile <= 1.0))
    throw std::invalid_argument("findCutCandidate: quantile must be in [0, 1]");

  const VoxelMesh &mesh = cutter.mesh();
  const VoxelHeuristics heuristics = heuristicPerVoxel(mesh, cubifiers);
  CutCandidate candidate;
  if (heuristics.finiteValues.empty())
    return candidate;

  const std::size_t region = lowestRegion(mesh, heuristics);
  candidate.threshold = quantileOf(finiteValuesIn(mesh, heuristics, region), quantile);
  candidate.cluster = largestLowCluster(mesh, heuristics, region, candidate.threshold);
  const auto [lo, hi] = mesh.bounds(candidate.cluster);
  candidate.clusterSize = hi - lo;
  candidate.barycenter = barycenterOf(mesh, candidate.cluster);

  candidate.worst = closestVoxel(mesh, candidate.cluster, candidate.barycenter);
  candidate.cubifier = heuristics.hexOf[candidate.worst].cubifier;
  candidate.hex = heuristics.hexOf[candidate.worst].hex;
  candidate.heuristic = heuristics.value[candidate.worst];

  candidate.dual = &cutter.dualRegionOf(candidate.worst);
  candidate.node = cutter.node(*candidate.dual);
  candidate.seed = voxelAt(mesh, candidate.barycenter);
  for (const Axis axis : allAxes)
    candidate.axisSeeds[axisIndex(axis)] = axisSeed(cutter, candidate, axis);

  const Cubifier &cubifier = cubifiers[candidate.cubifier];
  candidate.worstUvw = hexCenterUvw(cubifier, candidate.hex);
  candidate.nodeUvw = nodeUvwIn(cubifier, candidate.dual, candidate.node, candidate.worstUvw);
  candidate.clusterUvw =
      parametricBarycenter(candidate.cluster, heuristics.hexOf, cubifiers, candidate.cubifier);
  candidate.stretch = meanStretch(candidate.cluster, heuristics.hexOf, cubifiers);
  for (const Axis axis : allAxes) {
    const int minus = stepsUntilCut(cutter, candidate.worst, axis, -1);
    const int plus = stepsUntilCut(cutter, candidate.worst, axis, +1);
    candidate.steps[sideIndex(axis, -1)] = minus;
    candidate.steps[sideIndex(axis, +1)] = plus;
    candidate.maxReach[axisIndex(axis)] = std::max(minus, plus);
    candidate.minReach[axisIndex(axis)] = std::min(minus, plus);
    // A walk of 0: `worst` touches a cut face (or the boundary) normal to
    // `axis`, i.e. the barycenter lies on that cut: nothing to split.
    candidate.sumReach[axisIndex(axis)] = (minus == 0 || plus == 0) ? 0 : minus + plus;
    candidate.mulReach[axisIndex(axis)] = minus * plus;
  }
  candidate.axes = rankAxes(cutter, candidate, rule);
  return candidate;
}
