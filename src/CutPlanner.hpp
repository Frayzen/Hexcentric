#pragma once

#include "Cubifier.hpp"
#include "PerVoxel.hpp"
#include "VoxelMeshCutter.hpp"

#include <array>
#include <cstdint>
#include <vector>

// The next cut, from the scaled Jacobian of the primary regions' hexahedra
// (doc/algorithm.typ, "Next cut").

/// Per voxel, the steps of the cut heuristic. NaN (and primary -1) where the
/// voxel has no hexahedron: in no primary region, or one whose Cubifier failed.
struct CutHeuristic {
  /// Index in VoxelMeshCutter::primaryRegions() of the voxel's region, or -1.
  PerVoxel<std::int32_t> primary;
  /// Cubifier::jacobians() of the voxel's hexahedron.
  PerVoxel<double> jacobian;
  /// Cubifier::scaledJacobians() and Cubifier::hexDistortions() of the
  /// voxel's hexahedron, but 1 on the boundary of the primary region: a face
  /// neighbour is empty, outside the grid or in another primary region.
  /// There, skin staircases spoil them whatever the parametrization.
  PerVoxel<double> scaledJacobian;
  PerVoxel<double> normalizedDistortion;
  /// Cubifier::parametricVolumes(): V_hex.
  PerVoxel<double> parametricVolume;
  /// The heuristic: V_hex * (normalizedDistortion + scaledJacobian) / 2, so
  /// V_hex on the boundary.
  PerVoxel<double> cutHeuristic;
  /// Mean of the cutHeuristic of the voxel and of its face neighbours that
  /// have one. The start and the cluster use it.
  PerVoxel<double> smoothedHeuristic;
};

/// The heuristic of every voxel of `cubifiers`' primary regions. The
/// cubifiers must come from `cutter`'s current primary regions.
CutHeuristic computeCutHeuristic(const VoxelMeshCutter &cutter,
                                 const std::vector<Cubifier> &cubifiers);

/// The next cut: a cluster grown from the lowest smoothedHeuristic until it
/// reaches a second dual region; its barycenter projected onto the plane
/// separating the two dual regions (A); per axis, a cut halfway between A and
/// the furthest boundary. The caller tries each allowed one and keeps the
/// one giving the highest averageScaledJacobian().
struct CutPlan {
  /// The voxel the cluster is grown from (by default the lowest
  /// smoothedHeuristic, ties: lowest id), or EMPTY_VOXEL when no voxel has one.
  VoxelId start = EMPTY_VOXEL;
  /// Its primary region and that region's voxel count.
  int primary = -1;
  std::size_t regionVoxels = 0;
  /// The dual region of `start`, and the second dual region the cluster
  /// reached (nullptr if it reached none).
  const MeshRegion *startDual = nullptr;
  const MeshRegion *otherDual = nullptr;
  /// Face-connected voxels of the primary region grown from `start`, always
  /// adding the neighbour with the lowest smoothedHeuristic, up to and
  /// including the first voxel of another dual region (or until the region
  /// is used up). In order.
  std::vector<VoxelId> cluster;
  /// Bounding box of the cluster: cells [lo, hi).
  VoxelMesh::Index3 lo = VoxelMesh::Index3::Zero(), hi = VoxelMesh::Index3::Zero();
  /// The axes to cut along: X, Y, Z.
  std::vector<Axis> axes{Axis::X, Axis::Y, Axis::Z};
  /// Normal of the plane separating the two dual regions: the axis of the
  /// face `projection` is on.
  Axis separatingAxis = Axis::X;
  /// Mean of the cluster's voxel centers.
  VoxelMesh::Vec3 barycenter = VoxelMesh::Vec3::Zero();
  /// A: the barycenter projected onto the plane separating the two dual
  /// regions, as the nearest center of a face between a voxel of startDual
  /// and one of otherDual (ties: first found, by voxel id then axis and
  /// direction), so that it lies where they actually meet.
  VoxelMesh::Vec3 projection = VoxelMesh::Vec3::Zero();
  /// One cut per axis, in the order of `axes`. Empty when the cluster reached
  /// no second dual region; an axis with no link to cut on either side is
  /// left out.
  struct AxisCut {
    Axis axis = Axis::X;
    /// Side (+1 or -1) of the furthest boundary from the projection along
    /// `axis`: walking voxel by voxel through still-linked voxels, the mesh's
    /// surface or a cut stops the walk (ties: +1).
    int direction = +1;
    /// Links crossed by the walk on that side.
    VoxelMesh::Index reach = 0;
    /// The boundary: center of the face where the walk stops.
    VoxelMesh::Vec3 boundary = VoxelMesh::Vec3::Zero();
    /// The cut between `seed` and its +axis neighbour on the grid plane
    /// nearest to halfway between the projection and the boundary (on a tie,
    /// the one nearer the projection), kept on a link of the walk.
    VoxelMeshCutter::PlannedCut halfway;
    /// VoxelMeshCutter::canCut(): the seed is visible along both other axes.
    bool allowed = false;
  };
  std::vector<AxisCut> cuts;
};

/// The voxels with a smoothedHeuristic, from the lowest (ties: lowest id).
std::vector<VoxelId> voxelsByHeuristic(const CutHeuristic &heuristic);
/// The plan grown from the lowest smoothedHeuristic (empty if none).
CutPlan planNextCut(const VoxelMeshCutter &cutter, const CutHeuristic &heuristic);
/// The plan grown from voxel `start`.
CutPlan planCutFrom(const VoxelMeshCutter &cutter, const CutHeuristic &heuristic, VoxelId start);

/// Mean of `heuristic.scaledJacobian` (1 on the primary regions' boundaries)
/// over the voxels that have a hexahedron; NaN if none has.
double averageScaledJacobian(const CutHeuristic &heuristic);
