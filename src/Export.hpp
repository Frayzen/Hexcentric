#pragma once

#include "Cubifier.hpp"
#include "VoxelMeshCutter.hpp"

#include <string>
#include <vector>

/// Writes everything known about a cutter's mesh, dual and primary regions,
/// as files named `<prefix>_*`, all .vtu (or .pvd collections of .vtu):
///
///   _voxels.vtu         every voxel, with the per-voxel fields below
///   _dual.pvd           one part per dual region, same per-voxel fields
///   _primary.pvd        one part per primary region, same per-voxel fields
///   _cuts.vtu           cut faces: cut, axis
///   _nodes.vtu          one point per dual region, at its node (corner):
///                       dual, corner (i, j, k), target, parents, children,
///                       neighbours, voxels, primaries
///   _edges.vtu          primary edges as polylines: edge, axis, dual0,
///                       dual1, length (grid steps), primaries
///   _primary_skins.pvd  skin of each primary region: kind (0 surface,
///                       1 interface), side (0 X-, 1 X+, 2 Y-, 3 Y+, 4 Z-,
///                       5 Z+), region
///
/// Per-voxel fields: voxelId, cell (i, j, k), cutFaces (bits 2 * axis +
/// (dir > 0)), visibility (per axis, 1 if visible along it), canCut (per
/// axis, VoxelMeshCutter::canCut), boundaryDistance (6 components, see
/// BoundaryDistance.hpp), boundaryDepth (boundaryDepth()), dual, dualVoxels, dualNeighbours, dualParents / dualChildren
/// (count per axis), dualNode (world position of the dual region's corner),
/// dualNodeCorner (its grid corner), dualTarget, isNode (1 if the voxel has
/// its dual region's node as a corner), primary, primaryCorner (which corner
/// of its primary region the voxel's dual region is, 0..7).
///
/// Dual nodes are exported even if computePrimaryRegions() was not called or
/// failed (see VoxelMeshCutter::dualInfo). Primary fields are -1 then.
///
/// Returns the paths written. Throws std::runtime_error on failure.
std::vector<std::string> exportAll(VoxelMeshCutter& cutter, const std::string& prefix);

/// Writes the parametrizations of primary regions, one part per Cubifier:
///
///   _parametric.pvd  each region's hexahedra at their parametric position
///                    (u, v, w), in the unit cube moved by the region's
///                    coordinates (VoxelMeshCutter::primaryRegionCoordinates),
///                    so that neighbouring regions' cubes touch
///   _mapping.pvd     each region's hexahedra in world space, with (u, v, w)
///                    as point data
///
/// Point data: uvw, position (world), kind (Cubifier::NodeKind). Cell data:
/// voxelId, jacobian (see Cubifier::jacobians), inverted (1 if jacobian <= 0),
/// scaledJacobian (Cubifier::scaledJacobians), distortion (8 components, one
/// per Gauss point, Cubifier::distortions), normalizedDistortion (8
/// components) and minNormalizedDistortion (their minimum, see
/// Cubifier::normalizedDistortions), cutHeuristic (Cubifier::cutHeuristic),
/// bestCut (1 on the hexahedron with the smallest cutHeuristic of its region),
/// region (Cubifier::primaryIndex), coordinates (the region's coordinates).
///
/// Returns the paths written. Throws std::runtime_error on failure.
std::vector<std::string> exportParametric(const std::vector<Cubifier>& cubifiers,
                                          const std::string& prefix);
