#include "VoxelExporter.hpp"

#include "GridCellMesh.hpp"

#include <numeric>

namespace
{

std::vector<VoxelId> allVoxels(const VoxelMesh& mesh)
{
    std::vector<VoxelId> ids(static_cast<std::size_t>(mesh.voxelCount()));
    std::iota(ids.begin(), ids.end(), VoxelId{0});
    return ids;
}

void checkVoxels(const VoxelMesh& mesh, const std::vector<VoxelId>& voxels)
{
    for (const VoxelId v : voxels)
        if (!mesh.isValid(v))
            throw std::invalid_argument("VoxelExporter: invalid voxel id " + std::to_string(v));
}

} // namespace

VoxelExporter::VoxelExporter(const VoxelMesh& mesh, const std::string& idFieldName)
    : VoxelExporter(mesh, allVoxels(mesh), idFieldName)
{
}

VoxelExporter::VoxelExporter(const VoxelMesh& mesh, std::vector<VoxelId> voxels,
                             const std::string& idFieldName)
    : mesh_(mesh), voxels_(std::move(voxels))
{
    checkVoxels(mesh_, voxels_);
    const GridHexMesh hexahedra = voxelHexahedra(mesh_, voxels_);
    grid_ = makeVtuGrid(hexahedra.points(), hexahedra.cells());
    addField(IntField(idFieldName, hexahedra.groups()));
}
