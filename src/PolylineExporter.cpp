#include "PolylineExporter.hpp"

#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkIntArray.h>
#include <vtkNew.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

#include <stdexcept>

namespace
{

void write(vtkUnstructuredGrid* grid, const std::string& path, const char* who)
{
    vtkNew<vtkXMLUnstructuredGridWriter> writer;
    writer->SetFileName(path.c_str());
    writer->SetInputData(grid);
    writer->SetDataModeToAppended();
    writer->SetCompressorTypeToZLib();
    if (writer->Write() != 1)
        throw std::runtime_error(std::string(who) + ": failed to write '" + path + "'");
}

} // namespace

void writePolylines(const std::vector<Polyline>& lines, const std::string& path,
                    const std::vector<CellField>& fields)
{
    std::vector<vtkSmartPointer<vtkIntArray>> arrays;
    for (const CellField& f : fields)
        arrays.push_back(toVtkArray(f, lines.size()));

    vtkNew<vtkPoints> points;
    points->SetDataTypeToDouble();
    vtkNew<vtkUnstructuredGrid> grid;
    grid->SetPoints(points);
    grid->AllocateEstimate(static_cast<vtkIdType>(lines.size()), 2);

    std::vector<vtkIdType> ids;
    for (const Polyline& line : lines)
    {
        ids.clear();
        for (const Eigen::Vector3d& p : line)
            ids.push_back(points->InsertNextPoint(p.data()));
        grid->InsertNextCell(VTK_POLY_LINE, static_cast<vtkIdType>(ids.size()), ids.data());
    }

    for (const auto& array : arrays)
        grid->GetCellData()->AddArray(array);
    write(grid, path, "writePolylines");
}

void writePoints(const std::vector<Eigen::Vector3d>& points, const std::string& path,
                 const std::vector<CellField>& fields)
{
    std::vector<vtkSmartPointer<vtkIntArray>> arrays;
    for (const CellField& f : fields)
        arrays.push_back(toVtkArray(f, points.size()));

    vtkNew<vtkPoints> vtkPts;
    vtkPts->SetDataTypeToDouble();
    vtkNew<vtkUnstructuredGrid> grid;
    grid->SetPoints(vtkPts);
    grid->AllocateExact(static_cast<vtkIdType>(points.size()), static_cast<vtkIdType>(points.size()));
    for (const Eigen::Vector3d& p : points)
    {
        const vtkIdType id = vtkPts->InsertNextPoint(p.data());
        grid->InsertNextCell(VTK_VERTEX, 1, &id);
    }

    for (const auto& array : arrays)
        grid->GetCellData()->AddArray(array);
    write(grid, path, "writePoints");
}
