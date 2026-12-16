#include "RegionExporter.hpp"

#include "PvdWriter.hpp"

void writeRegionsPvd(
    const std::vector<const MeshRegion*>& regions, const std::string& pvdPath,
    const std::function<void(VoxelExporter& exporter, std::size_t region)>& addFields)
{
    writePvd(pvdPath, regions.size(), [&](std::size_t index, const std::string& path) {
        const MeshRegion& region = *regions[index];
        VoxelExporter exporter(region.mesh(), region.voxels());
        exporter.addField(IntField("region", std::vector<std::int32_t>(region.size(), static_cast<std::int32_t>(index))));
        if (addFields)
            addFields(exporter, index);
        exporter.write(path);
    });
}
