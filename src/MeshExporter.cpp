#include "MeshExporter.hpp"

namespace
{

void addFieldsAndWrite(VtuGrid& grid, const std::vector<IntField>& fields, const std::string& path)
{
    for (const IntField& field : fields)
        grid.addCellField(field);
    grid.write(path);
}

} // namespace

void writePolylines(const std::vector<Polyline>& lines, const std::string& path,
                    const std::vector<IntField>& fields, const std::vector<RealField>& realFields)
{
    VtuGrid grid;
    for (const Polyline& line : lines)
    {
        std::vector<vtkIdType> pointIds;
        for (const Eigen::Vector3d& p : line)
            pointIds.push_back(grid.addPoint(p));
        grid.addCell(VTK_POLY_LINE, pointIds);
    }
    for (const RealField& field : realFields)
        grid.addCellField(field);
    addFieldsAndWrite(grid, fields, path);
}

void writePoints(const std::vector<Eigen::Vector3d>& points, const std::string& path,
                 const std::vector<IntField>& fields, const std::vector<RealField>& realFields)
{
    VtuGrid grid;
    for (const Eigen::Vector3d& p : points)
        grid.addCell(VTK_VERTEX, {grid.addPoint(p)});
    for (const RealField& field : realFields)
        grid.addCellField(field);
    addFieldsAndWrite(grid, fields, path);
}
