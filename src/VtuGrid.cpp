#include "VtuGrid.hpp"

#include <vtkCellData.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkXMLUnstructuredGridWriter.h>

VtuGrid::VtuGrid()
    : grid_(vtkSmartPointer<vtkUnstructuredGrid>::New())
{
    vtkNew<vtkPoints> points;
    points->SetDataTypeToDouble();
    grid_->SetPoints(points);
    grid_->AllocateEstimate(1, 8);
}

vtkIdType VtuGrid::addPoint(const Eigen::Vector3d& position)
{
    return grid_->GetPoints()->InsertNextPoint(position.data());
}

void VtuGrid::addCell(VTKCellType type, const std::vector<vtkIdType>& pointIds)
{
    grid_->InsertNextCell(type, static_cast<vtkIdType>(pointIds.size()), pointIds.data());
}

void VtuGrid::addCellArray(vtkDataArray* array)
{
    grid_->GetCellData()->AddArray(array);
}

void VtuGrid::addPointArray(vtkDataArray* array)
{
    grid_->GetPointData()->AddArray(array);
}

void VtuGrid::write(const std::string& path) const
{
    vtkNew<vtkXMLUnstructuredGridWriter> writer;
    writer->SetFileName(path.c_str());
    writer->SetInputData(grid_);
    writer->SetDataModeToAppended();
    writer->SetCompressorTypeToZLib();
    if (writer->Write() != 1)
        throw std::runtime_error("failed to write '" + path + "'");
}
