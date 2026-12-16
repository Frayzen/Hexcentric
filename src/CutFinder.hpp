#pragma once

#include "Cubifier.hpp"
#include "VoxelMeshCutter.hpp"

#include <array>
#include <vector>

/// Where the next cut should go, from the cut heuristic of every primary
/// region's parametrization.
struct CutCandidate
{
    /// Heuristic threshold: the `quantile` of all finite cutHeuristic()
    /// values. Hexahedra at or below it are "low".
    double threshold = 0.0;
    /// The largest cluster of low hexahedra: their voxels, connected through
    /// faces (across primary regions too). Ties go to the cluster holding
    /// the lowest voxel id.
    std::vector<VoxelId> cluster;
    /// The cluster's barycenter (mean of its voxel centers), in world space.
    VoxelMesh::Vec3 barycenter = VoxelMesh::Vec3::Zero();

    /// The cluster's voxel closest to the barycenter (which may lie outside
    /// the cluster): where the cut is aimed. Its Cubifier (index in the list
    /// given), hexahedron and heuristic.
    VoxelId worst = EMPTY_VOXEL;
    std::size_t cubifier = 0;
    int hex = -1;
    double heuristic = 0.0;
    /// The dual region containing `worst`, and its node (a grid corner).
    const MeshRegion* dual = nullptr;
    VoxelMesh::Index3 node = VoxelMesh::Index3::Zero();
    /// The voxel of `dual` closest to the midpoint between the center of
    /// `worst` and the node: where to cut.
    VoxelId seed = EMPTY_VOXEL;
    /// Axes to cut along, best first: those allowed at `seed`
    /// (VoxelMeshCutter::canCut), by decreasing component of the vector from
    /// the worst voxel's center to the node. A cut normal to the largest one
    /// best separates the worst voxel from the node. Ties keep X, Y, Z order.
    std::vector<Axis> axes;
};

/// Finds the next cut candidate. Returns a candidate with hex == -1 if no
/// hexahedron has a finite heuristic (or there are no Cubifiers).
///
/// `quantile`, in [0, 1], sets which hexahedra count as low (see
/// CutCandidate::threshold): 0 keeps only the lowest value(s). Throws
/// std::invalid_argument outside [0, 1].
///
/// The cubifiers must come from `cutter`'s current primary regions.
CutCandidate findCutCandidate(const VoxelMeshCutter& cutter, const std::vector<Cubifier>& cubifiers,
                              double quantile = 0.05);
