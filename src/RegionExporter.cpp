#include "RegionExporter.hpp"

#include "PvdWriter.hpp"
#include "VoxelExporter.hpp"

#include <vtkIntArray.h>

void writeRegionsPvd(
    const std::vector<const MeshRegion*>& regions, const std::string& pvdPath,
    const std::function<void(VoxelExporter& exporter, std::size_t region)>& addFields)
{
    writePvd(pvdPath, regions.size(), [&](std::size_t i, const std::string& path) {
        const MeshRegion& region = *regions[i];

        VoxelExporter exporter(region.mesh(), region.voxels());
        vtkNew<vtkIntArray> index;
        index->SetName("region");
        index->SetNumberOfTuples(static_cast<vtkIdType>(region.size()));
        index->Fill(static_cast<double>(i));
        exporter.grid()->GetCellData()->AddArray(index);
        if (addFields)
            addFields(exporter, i);
        exporter.write(path);
    });
}
