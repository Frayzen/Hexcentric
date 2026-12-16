#pragma once

#include "MeshRegion.hpp"
#include "VoxelExporter.hpp"

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

/// Writes regions as a ParaView collection: one .vtu file per region (the
/// hexahedra of its voxels) and a .pvd file listing them, one part per region.
///
/// For `out/dual.pvd`, region i is written to `out/dual/dual_<i>.vtu`. Each
/// region file has the cell arrays "voxelId" and "region" (= i, constant, to
/// color by region), plus whatever `addFields(exporter, i)` adds (e.g. mesh
/// wide VoxelFields, sampled at the region's voxels). All regions must be on
/// the same mesh.
///
/// Throws std::runtime_error on failure.
void writeRegionsPvd(
    const std::vector<const MeshRegion*>& regions, const std::string& pvdPath,
    const std::function<void(VoxelExporter& exporter, std::size_t region)>& addFields = {});
