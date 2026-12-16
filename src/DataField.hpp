#pragma once

#include <Eigen/Core>

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

/// Named values attached to the points or cells of an exported dataset:
/// `components` values per element, element after element.
template <typename T>
struct DataField
{
    std::string name;
    int components = 1;
    std::vector<T> values;

    DataField() = default;
    explicit DataField(std::string fieldName, std::vector<T> fieldValues = {}, int componentCount = 1)
        : name(std::move(fieldName)), components(componentCount), values(std::move(fieldValues))
    {
    }

    std::size_t tupleCount() const
    {
        return components > 0 ? values.size() / static_cast<std::size_t>(components) : 0;
    }

    void add(const T& value) { values.push_back(value); }

    template <typename Derived>
    void addTuple(const Eigen::DenseBase<Derived>& tuple)
    {
        for (Eigen::Index i = 0; i < tuple.size(); ++i)
            values.push_back(static_cast<T>(tuple(i)));
    }
};

using IntField = DataField<std::int32_t>;
using RealField = DataField<double>;
