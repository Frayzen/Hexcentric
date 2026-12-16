#pragma once

#include "VoxelMesh.hpp"

#include <string>

/// Voxelizes a tetrahedral VTK mesh: legacy .vtk or XML .vtu unstructured grid.
///
/// Voxels are cubes. Their side is chosen so the shortest axis of the mesh's
/// bounding box spans exactly `minVoxelsPerAxis` voxels; the other axes get as
/// many voxels as needed to cover the mesh, so the grid may overflow the
/// bounding box slightly on those axes.
///
/// A voxel is created for every cell whose center lies inside a tetrahedron.
/// Other cells are ignored (a warning is printed for non-tetrahedral volume
/// cells; lower-dimensional ones, like Gmsh boundary elements, are skipped
/// silently).
///
/// Throws std::invalid_argument if minVoxelsPerAxis < 1, and
/// std::runtime_error if the file cannot be read or the mesh is flat.
VoxelMesh loadTetMesh(const std::string& path, int minVoxelsPerAxis);
