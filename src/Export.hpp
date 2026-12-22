#pragma once

#include "Cubifier.hpp"
#include "CutFinder.hpp"
#include "CutPlanner.hpp"
#include "VoxelMeshCutter.hpp"

#include <string>
#include <vector>

// Every output is a .vtu file, or a .pvd collection of .vtu files, named
// `<prefix>_*`. doc/main.typ lists their fields and values. Each function
// returns the paths written and throws std::runtime_error on failure.

/// _voxels.vtu, _dual.pvd, _primary.pvd, _boundary_assigned.vtu,
/// _interfaces.vtu, _after_flooding.vtu, _cuts.vtu,
/// _nodes.vtu, _edges.vtu, _edge_steps.vtu and _primary_skins.pvd. Works whether or not primary regions exist.
std::vector<std::string> exportAll(VoxelMeshCutter& cutter, const std::string& prefix);

/// _parametric.pvd: each region's hexahedra at their (u, v, w), moved by the
/// region's coordinates (VoxelMeshCutter::primaryRegionCoordinates).
/// Its metric fields are the same as _heuristic.vtu's (see exportCutPlan).
std::vector<std::string> exportParametric(const std::vector<Cubifier>& cubifiers, const CutHeuristic& heuristic,
                                          const std::string& prefix);

/// _next_cut.vtu: points with a "role" field: the cluster's center voxel (0),
/// the dual node (1), the seed (2), the barycenter (3) and the cluster's voxels (4).
std::vector<std::string> exportCutCandidate(const VoxelMesh& mesh, const CutCandidate& candidate,
                                            const std::string& prefix);

/// _heuristic.vtu: every voxel, with its primary region, its hexahedron's
/// metrics (jacobian, inverted, scaledJacobian, normalizedDistortion,
/// cutHeuristic; NaN
/// without a hexahedron, the same fields as in _parametric.pvd) and whether
/// it is in the plan's cluster.
/// _next_cut.vtu: points with a "role" field: the start voxel (0), the cut's
/// seed (1), the cluster's voxels (2), its barycenter (3) and the barycenter
/// projected onto the two dual regions' shared faces (4) and, per axis, the
/// furthest boundary from it (5); and, on the seeds and boundaries, the cut
/// "axis" (-1 elsewhere), one per axis in the order tried.
std::vector<std::string> exportCutPlan(const VoxelMesh& mesh, const CutHeuristic& heuristic,
                                       const CutPlan& plan, const std::string& prefix);
