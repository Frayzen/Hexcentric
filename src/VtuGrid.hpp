#pragma once

#include "DataField.hpp"

#include <Eigen/Core>

#include <vtkAOSDataArrayTemplate.h>
#include <vtkCellType.h>
#include <vtkSmartPointer.h>
#include <vtkUnstructuredGrid.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

/// Builds a VTK unstructured grid, point by point and cell by cell, with
/// point and cell fields, and writes it as a compressed binary .vtu file.
///
///     VtuGrid grid = makeVtuGrid(points, hexahedra);
///     grid.addCellField(RealField("quality", values));
///     grid.write("out.vtu");
class VtuGrid
{
public:
    VtuGrid();

    vtkIdType addPoint(const Eigen::Vector3d& position);
    void addCell(VTKCellType type, const std::vector<vtkIdType>& pointIds);

    vtkIdType pointCount() const { return grid_->GetNumberOfPoints(); }
    vtkIdType cellCount() const { return grid_->GetNumberOfCells(); }

    /// Throws std::invalid_argument unless the field has one tuple per cell.
    template <typename T>
    void addCellField(const DataField<T>& field);
    /// Throws std::invalid_argument unless the field has one tuple per point.
    template <typename T>
    void addPointField(const DataField<T>& field);

    vtkUnstructuredGrid* grid() const { return grid_; }

    /// Throws std::runtime_error on failure.
    void write(const std::string& path) const;

private:
    template <typename T>
    static vtkSmartPointer<vtkAOSDataArrayTemplate<T>> toVtkArray(const DataField<T>& field,
                                                                  vtkIdType tuples);
    void addCellArray(vtkDataArray* array);
    void addPointArray(vtkDataArray* array);

    vtkSmartPointer<vtkUnstructuredGrid> grid_;
};

/// The VTK cell type of cells made of N points: vertex, line, quad or hexahedron.
template <std::size_t N>
constexpr VTKCellType vtkCellTypeOf()
{
    static_assert(N == 1 || N == 2 || N == 4 || N == 8, "no VTK cell type for this point count");
    if constexpr (N == 1)
        return VTK_VERTEX;
    else if constexpr (N == 2)
        return VTK_LINE;
    else if constexpr (N == 4)
        return VTK_QUAD;
    else
        return VTK_HEXAHEDRON;
}

/// A grid of `points` and `cells` (point indices).
template <std::size_t N>
VtuGrid makeVtuGrid(const std::vector<Eigen::Vector3d>& points,
                    const std::vector<std::array<std::int32_t, N>>& cells)
{
    VtuGrid grid;
    for (const Eigen::Vector3d& p : points)
        grid.addPoint(p);
    for (const auto& cell : cells)
        grid.addCell(vtkCellTypeOf<N>(), std::vector<vtkIdType>(cell.begin(), cell.end()));
    return grid;
}

template <typename T>
vtkSmartPointer<vtkAOSDataArrayTemplate<T>> VtuGrid::toVtkArray(const DataField<T>& field,
                                                                vtkIdType tuples)
{
    const auto expected = static_cast<std::size_t>(tuples) * static_cast<std::size_t>(field.components);
    if (field.components < 1 || field.values.size() != expected)
        throw std::invalid_argument("field '" + field.name + "' has " +
                                    std::to_string(field.values.size()) + " values, expected " +
                                    std::to_string(tuples) + " x " +
                                    std::to_string(field.components));
    auto array = vtkSmartPointer<vtkAOSDataArrayTemplate<T>>::New();
    array->SetName(field.name.c_str());
    array->SetNumberOfComponents(field.components);
    array->SetNumberOfTuples(tuples);
    std::copy(field.values.begin(), field.values.end(), array->GetPointer(0));
    return array;
}

template <typename T>
void VtuGrid::addCellField(const DataField<T>& field)
{
    addCellArray(toVtkArray(field, cellCount()));
}

template <typename T>
void VtuGrid::addPointField(const DataField<T>& field)
{
    addPointArray(toVtkArray(field, pointCount()));
}
