#pragma once

#include <vtkIntArray.h>
#include <vtkSmartPointer.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/// Integer values per cell (quad, polyline, point...), exported as a cell array.
/// `values` holds `components` values per cell, cell after cell.
struct CellField
{
    std::string name;
    int components = 1;
    std::vector<std::int32_t> values;

    CellField() = default;
    CellField(std::string n, std::vector<std::int32_t> v, int comps = 1)
        : name(std::move(n)), components(comps), values(std::move(v))
    {
    }

    std::size_t cellCount() const
    {
        return components > 0 ? values.size() / static_cast<std::size_t>(components) : 0;
    }
};

/// The VTK array for `field`. Throws std::invalid_argument unless it holds
/// exactly `cells` cells.
inline vtkSmartPointer<vtkIntArray> toVtkArray(const CellField& field, std::size_t cells)
{
    if (field.components < 1 ||
        field.values.size() != cells * static_cast<std::size_t>(field.components))
        throw std::invalid_argument("field '" + field.name + "' has " +
                                    std::to_string(field.values.size()) + " values, expected " +
                                    std::to_string(cells) + " x " +
                                    std::to_string(field.components));
    auto array = vtkSmartPointer<vtkIntArray>::New();
    array->SetName(field.name.c_str());
    array->SetNumberOfComponents(field.components);
    array->SetNumberOfTuples(static_cast<vtkIdType>(cells));
    std::copy(field.values.begin(), field.values.end(), array->GetPointer(0));
    return array;
}
