#include "VoxelExporter.hpp"

#include <vtkCellType.h>
#include <vtkPoints.h>
#include <vtkXMLUnstructuredGridWriter.h>

#include <stdexcept>
#include <unordered_map>

void VoxelExporter::buildGeometry()
{
    using Index = VoxelMesh::Index;
    using Index3 = VoxelMesh::Index3;

    // Grid corners are shared between voxels: each one becomes a single point.
    std::unordered_map<Index, vtkIdType> pointOf;
    vtkNew<vtkPoints> points;
    points->SetDataTypeToDouble();

    auto point = [&](const Index3& c) {
        auto [it, inserted] = pointOf.try_emplace(mesh_.cornerIndex(c), 0);
        if (inserted)
            it->second = points->InsertNextPoint(mesh_.cornerPosition(c).data());
        return it->second;
    };

    // VTK_HEXAHEDRON corner order: bottom face counter-clockwise, then top.
    static const int hexCorners[8][3] = {
        {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
        {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1},
    };

    const vtkIdType count = static_cast<vtkIdType>(voxels_.size());
    grid_->AllocateExact(count, 8 * count);
    for (const VoxelId id : voxels_)
    {
        const Index3& ijk = mesh_.position(id);
        vtkIdType hex[8];
        for (int v = 0; v < 8; ++v)
            hex[v] = point(ijk + Index3(hexCorners[v][0], hexCorners[v][1], hexCorners[v][2]));
        grid_->InsertNextCell(VTK_HEXAHEDRON, 8, hex);
    }
    grid_->SetPoints(points);
}

bool VoxelExporter::hasField(const std::string& name) const
{
    return grid_->GetCellData()->HasArray(name.c_str()) != 0;
}

void VoxelExporter::removeField(const std::string& name)
{
    grid_->GetCellData()->RemoveArray(name.c_str());
}

void VoxelExporter::write(const std::string& path) const
{
    vtkNew<vtkXMLUnstructuredGridWriter> writer;
    writer->SetFileName(path.c_str());
    writer->SetInputData(grid_);
    writer->SetDataModeToAppended();
    writer->SetCompressorTypeToZLib();
    if (writer->Write() != 1)
        throw std::runtime_error("VoxelExporter: failed to write '" + path + "'");
}
