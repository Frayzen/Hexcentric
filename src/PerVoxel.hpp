#pragma once

#include "VoxelMesh.hpp"

#include <cstddef>
#include <vector>

/// One value of type T per voxel of a VoxelMesh, indexed by VoxelId.
///
/// Unlike VoxelField, which covers every grid cell, it only stores the voxels.
template <typename T>
class PerVoxel
{
public:
    PerVoxel() = default;
    explicit PerVoxel(const VoxelMesh& mesh, const T& fill = T{})
        : values_(static_cast<std::size_t>(mesh.voxelCount()), fill)
    {
    }

    T& operator[](VoxelId id) { return values_[static_cast<std::size_t>(id)]; }
    const T& operator[](VoxelId id) const { return values_[static_cast<std::size_t>(id)]; }

    std::size_t size() const { return values_.size(); }
    void fill(const T& value) { values_.assign(values_.size(), value); }

    auto begin() { return values_.begin(); }
    auto end() { return values_.end(); }
    auto begin() const { return values_.begin(); }
    auto end() const { return values_.end(); }

private:
    std::vector<T> values_;
};
