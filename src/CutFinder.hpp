#pragma once

#include "Cubifier.hpp"
#include "VoxelMeshCutter.hpp"

#include <array>
#include <vector>

/// How findCutCandidate() orders the axes to cut along.
enum class AxisRule {
  /// The cluster grows from the lowest heuristic until it touches the 4 dual
  /// regions of one side of its box; the only axis is the one normal to
  /// that side. A cluster with fewer than `minClusterShare` of its primary
  /// region's voxels is dropped and grown again from the next lowest voxel
  /// outside the clusters tried. Ignores the quantile.
  FourDualSide,
  ClusterThinnest,      ///< smallest side of the cluster's bounding box first
  CenterDistance,       ///< largest |worstUvw - 0.5| first
  Distortion,           ///< smallest stretch (most squeezed) first
  ParametricSeparation, ///< largest |nodeUvw - clusterUvw| first
  MaxReach,             ///< largest reach from `worst` (furthest straight walk) first
  MinReach,             ///< smallest reach from `worst` (furthest straight walk) first
  MulReach,
  SumReach,
};

/// Where the next cut should go, from the cut heuristic of every primary
/// region (doc/algorithm.typ, "Next cut").
struct CutCandidate {
  /// The quantile of the finite heuristics of the cluster's primary region
  /// (the one holding the lowest heuristic): its hexahedra at or below it
  /// are "low". With AxisRule::FourDualSide, the largest heuristic of the
  /// grown cluster.
  double threshold = 0.0;
  /// The largest face-connected cluster of low voxels of that primary
  /// region (ties: the one holding the lowest voxel id), or with
  /// AxisRule::FourDualSide the grown cluster; its bounding box size and
  /// barycenter.
  std::vector<VoxelId> cluster;
  VoxelMesh::Index3 clusterSize = VoxelMesh::Index3::Zero();
  VoxelMesh::Vec3 barycenter = VoxelMesh::Vec3::Zero();

  /// The cluster's voxel closest to the barycenter, with its Cubifier (index
  /// in the list given), hexahedron and heuristic.
  VoxelId worst = EMPTY_VOXEL;
  std::size_t cubifier = 0;
  int hex = -1;
  double heuristic = 0.0;
  /// The dual region of `worst` and its node.
  const MeshRegion *dual = nullptr;
  VoxelMesh::Index3 node = VoxelMesh::Index3::Zero();
  /// The voxel holding the cluster's barycenter, or EMPTY_VOXEL if the
  /// barycenter is on an empty cell or outside the grid.
  VoxelId seed = EMPTY_VOXEL;
  /// Per axis: where to cut along it. `seed` if the cut is allowed there
  /// (VoxelMeshCutter::canCut); otherwise, from the surface voxel nearest to
  /// the barycenter, the nearest surface voxel reached by walking the
  /// surface where it is allowed. EMPTY_VOXEL if none.
  std::array<VoxelId, 3> axisSeeds{EMPTY_VOXEL, EMPTY_VOXEL, EMPTY_VOXEL};
  /// (u, v, w) of the center of `worst`'s hexahedron, and of the node.
  VoxelMesh::Vec3 worstUvw = VoxelMesh::Vec3::Zero();
  VoxelMesh::Vec3 nodeUvw = VoxelMesh::Vec3::Zero();
  /// Parametric barycenter of the cluster: mean (u, v, w) of the centers of
  /// its hexahedra in `worst`'s Cubifier (the others map to other cubes).
  VoxelMesh::Vec3 clusterUvw = VoxelMesh::Vec3::Zero();
  /// Per axis: mean over the cluster of the length of the column of
  /// d(u, v, w) / dx (Cubifier::mapJacobian).
  VoxelMesh::Vec3 stretch = VoxelMesh::Vec3::Zero();
  /// Per axis: voxel steps from `worst` along -axis and +axis (index
  /// sideIndex(axis, dir)) before a cut face or the mesh's boundary.
  std::array<int, 6> steps{};
  /// Per axis: max of its two steps, the furthest one can walk from `worst`.
  VoxelMesh::Index3 maxReach = VoxelMesh::Index3::Zero();
  /// Per axis: max of its two steps, the furthest one can walk from `worst`.
  VoxelMesh::Index3 minReach = VoxelMesh::Index3::Zero();
  /// Per axis: product of its two steps, the length of the straight run through
  /// `worst` between cut faces or boundaries (minus `worst` itself);
  VoxelMesh::Index3 mulReach = VoxelMesh::Index3::Zero();
  /// Per axis: sum of its two steps, the length of the straight run through
  /// `worst` between cut faces or boundaries (minus `worst` itself); 0 if
  /// either step is 0, `worst` then lying on a cut (or the boundary).
  VoxelMesh::Index3 sumReach = VoxelMesh::Index3::Zero();
  /// Axes with an axis seed, best first by the AxisRule; ties keep X, Y, Z
  /// order. With AxisRule::FourDualSide, only the axis normal to the side
  /// the grown cluster reached (none if it reached none).
  std::vector<Axis> axes;
};

/// Returns a candidate with hex == -1 if no hexahedron has a finite
/// heuristic. Throws std::invalid_argument if `quantile` or `minClusterShare`
/// is not in [0, 1]. `minClusterShare` is only used by AxisRule::FourDualSide.
/// The cubifiers must come from `cutter`'s current primary regions.
CutCandidate findCutCandidate(const VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                              double quantile = 0.01, AxisRule rule = AxisRule::FourDualSide,
                              double minClusterShare = 0.05);
