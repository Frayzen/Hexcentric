#pragma once

#include "MeshRegion.hpp"
#include "VoxelExporter.hpp"

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

/// Writes regions as a ParaView collection (see writePvd), one part per
/// region: its voxels as hexahedra, with the cell fields "voxelId", "region"
/// (the region's index) and whatever `addFields(exporter, region)` adds.
/// All regions must be on the same mesh. Throws std::runtime_error on failure.
void writeRegionsPvd(
    const std::vector<const MeshRegion*>& regions, const std::string& pvdPath,
    const std::function<void(VoxelExporter& exporter, std::size_t region)>& addFields = {});
