#include "QuadMeshExporter.hpp"

#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkIntArray.h>
#include <vtkNew.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

#include <stdexcept>

void writeQuadMesh(const QuadMesh& mesh, const std::string& path, const std::string& groupName,
                   const std::vector<CellField>& fields)
{
    std::vector<vtkSmartPointer<vtkIntArray>> arrays;
    for (const CellField& f : fields)
        arrays.push_back(toVtkArray(f, mesh.quadCount()));

    vtkNew<vtkPoints> points;
    points->SetDataTypeToDouble();
    points->SetNumberOfPoints(static_cast<vtkIdType>(mesh.pointCount()));
    for (std::size_t i = 0; i < mesh.pointCount(); ++i)
        points->SetPoint(static_cast<vtkIdType>(i), mesh.points()[i].data());

    vtkNew<vtkUnstructuredGrid> grid;
    grid->SetPoints(points);
    grid->AllocateExact(static_cast<vtkIdType>(mesh.quadCount()),
                        4 * static_cast<vtkIdType>(mesh.quadCount()));

    vtkNew<vtkIntArray> groups;
    groups->SetName(groupName.c_str());
    groups->SetNumberOfTuples(static_cast<vtkIdType>(mesh.quadCount()));

    for (std::size_t q = 0; q < mesh.quadCount(); ++q)
    {
        const QuadMesh::Quad& quad = mesh.quads()[q];
        const vtkIdType ids[4] = {quad[0], quad[1], quad[2], quad[3]};
        grid->InsertNextCell(VTK_QUAD, 4, ids);
        groups->SetValue(static_cast<vtkIdType>(q), mesh.groups()[q]);
    }
    grid->GetCellData()->AddArray(groups);

    for (const auto& array : arrays)
        grid->GetCellData()->AddArray(array);

    vtkNew<vtkXMLUnstructuredGridWriter> writer;
    writer->SetFileName(path.c_str());
    writer->SetInputData(grid);
    writer->SetDataModeToAppended();
    writer->SetCompressorTypeToZLib();
    if (writer->Write() != 1)
        throw std::runtime_error("writeQuadMesh: failed to write '" + path + "'");
}
