#pragma once

#include "Cubifier.hpp"
#include "CutFinder.hpp"
#include "VoxelMeshCutter.hpp"

#include <string>
#include <vector>

// Every output is a .vtu file, or a .pvd collection of .vtu files, named
// `<prefix>_*`. doc/main.typ lists their fields and values. Each function
// returns the paths written and throws std::runtime_error on failure.

/// _voxels.vtu, _dual.pvd, _primary.pvd, _cuts.vtu, _nodes.vtu, _edges.vtu
/// and _primary_skins.pvd. Works whether or not primary regions exist.
std::vector<std::string> exportAll(VoxelMeshCutter& cutter, const std::string& prefix);

/// _parametric.pvd (each region's hexahedra at their (u, v, w), moved by the
/// region's coordinates, VoxelMeshCutter::primaryRegionCoordinates) and
/// _mapping.pvd (the same hexahedra in world space).
std::vector<std::string> exportParametric(const std::vector<Cubifier>& cubifiers, const std::string& prefix);

/// _next_cut.vtu: points with a "role" field: the cluster's center voxel (0),
/// the dual node (1), the seed (2), the barycenter (3) and the cluster's voxels (4).
std::vector<std::string> exportCutCandidate(const VoxelMesh& mesh, const CutCandidate& candidate,
                                            const std::string& prefix);
