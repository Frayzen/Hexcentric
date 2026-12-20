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
  /// Cubifier::scaledJacobians() of the voxel's hexahedron.
  PerVoxel<double> scaledJacobian;
  /// The same, but 1 on the boundary of the primary region: a face neighbour
  /// is empty, outside the grid or in another primary region. There, skin
  /// staircases make the scaled Jacobian 0 whatever the parametrization.
  PerVoxel<double> boundedScaledJacobian;
  /// boundedScaledJacobian averaged over the 3 x 3 x 3 voxels around, those in
  /// the same primary region only, with weights 1 (the voxel and its 6 face
  /// neighbours), 0.5 (12 edge neighbours) and 0.25 (8 corner neighbours).
  PerVoxel<double> smoothed;
};

/// The weight of the smoothing stencil for an offset in {-1, 0, 1}^3: 1 for
/// the center and the face neighbours, halved for each further nonzero
/// component (the 2D stencil [0.5 1 0.5; 1 1 1; 0.5 1 0.5], in 3D).
double smoothingWeight(const VoxelMesh::Index3 &offset);

/// The heuristic of every voxel of `cubifiers`' primary regions. The
/// cubifiers must come from `cutter`'s current primary regions.
CutHeuristic computeCutHeuristic(const VoxelMeshCutter &cutter,
                                 const std::vector<Cubifier> &cubifiers);

/// The next cut: a cluster grown from the lowest smoothed heuristic until it
/// reaches a second dual region; its barycenter projected onto the plane
/// separating the two dual regions (A); along the axes of its bounding box
/// from the longest, but never the separating plane's normal (the other one is
/// the fallback when a cut does not work), a cut halfway between A and the
/// furthest boundary, worked out again for each axis.
struct CutPlan {
  /// The voxel with the lowest smoothed heuristic (ties: lowest id), or
  /// EMPTY_VOXEL when no voxel has one.
  VoxelId start = EMPTY_VOXEL;
  /// Its primary region and that region's voxel count.
  int primary = -1;
  std::size_t regionVoxels = 0;
  /// The dual region of `start`, and the second dual region the cluster
  /// reached (nullptr if it reached none).
  const MeshRegion *startDual = nullptr;
  const MeshRegion *otherDual = nullptr;
  /// Face-connected voxels of the primary region grown from `start`, always
  /// adding the neighbour with the lowest smoothed heuristic, up to and
  /// including the first voxel of another dual region (or until the region
  /// is used up). In order.
  std::vector<VoxelId> cluster;
  /// Bounding box of the cluster: cells [lo, hi).
  VoxelMesh::Index3 lo = VoxelMesh::Index3::Zero(), hi = VoxelMesh::Index3::Zero();
  /// The axes to cut along, by decreasing size of the bounding box (ties: X,
  /// Y, Z), without `separatingAxis` once it is known.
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
  /// One cut per axis, in the order of `axes`, to be tried in order, keeping
  /// the first that works. Empty when the cluster reached no second dual
  /// region; an axis with no link to cut on either side is left out.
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
    /// The cut: between `seed` and its +axis neighbour, the grid plane
    /// nearest to halfway between the projection and the boundary (on a tie,
    /// the one nearer the projection), kept on a link of the walk.
    VoxelMeshCutter::PlannedCut cut;
  };
  std::vector<AxisCut> cuts;
};

CutPlan planNextCut(const VoxelMeshCutter &cutter, const CutHeuristic &heuristic);
