#pragma once

#include "VoxelMesh.hpp"

#include <Eigen/Core>
#include <unsupported/Eigen/CXX11/Tensor>

#include <cassert>

/// Per-voxel data of type T defined on a VoxelMesh.
///
/// A field only stores values: the geometry (origin, voxel size) belongs to
/// the mesh it was created from. Its dimensions and memory layout match the
/// mesh, so field(i, j, k) is the value of mesh voxel (i, j, k).
///
///     VoxelMesh mesh(64, 64, 64, Eigen::Vector3d::Constant(0.1));
///     VoxelField<double> distance(mesh);
///     VoxelField<Eigen::Vector3d> normal(mesh, Eigen::Vector3d::UnitZ());
template <typename T>
class VoxelField
{
public:
    using Scalar = T;
    using Storage = Eigen::Tensor<T, 3, Eigen::ColMajor>;
    using Index = Eigen::Index;
    using Index3 = Eigen::Array<Index, 3, 1>;

    VoxelField() = default;

    /// A field covering every voxel of `mesh`, initialized to `fill`.
    explicit VoxelField(const VoxelMesh& mesh, const T& fill = T{})
        : data_(mesh.nx(), mesh.ny(), mesh.nz())
    {
        data_.setConstant(fill);
    }

    // --- Dimensions ---------------------------------------------------------

    Index nx() const { return data_.dimension(0); }
    Index ny() const { return data_.dimension(1); }
    Index nz() const { return data_.dimension(2); }
    Index3 dims() const { return {nx(), ny(), nz()}; }
    Index size() const { return data_.size(); }
    bool empty() const { return data_.size() == 0; }

    /// True if this field has the same dimensions as `mesh`.
    bool matches(const VoxelMesh& mesh) const
    {
        return (dims() == mesh.dims()).all();
    }

    // --- Voxel access -------------------------------------------------------

    T& operator()(Index i, Index j, Index k) { return data_(i, j, k); }
    const T& operator()(Index i, Index j, Index k) const { return data_(i, j, k); }

    T& operator()(const Index3& ijk) { return data_(ijk[0], ijk[1], ijk[2]); }
    const T& operator()(const Index3& ijk) const { return data_(ijk[0], ijk[1], ijk[2]); }

    void fill(const T& value) { data_.setConstant(value); }

    /// Underlying tensor, for Eigen tensor expressions (reductions, slicing...).
    Storage& tensor() { return data_; }
    const Storage& tensor() const { return data_; }

    /// Raw contiguous buffer, same x-fastest layout as VoxelMesh.
    T* data() { return data_.data(); }
    const T* data() const { return data_.data(); }

private:
    Storage data_;
};
