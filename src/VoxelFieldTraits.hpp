#pragma once

#include <Eigen/Core>

#include <array>
#include <cstdint>
#include <type_traits>

/// Describes how a per-voxel value of type T is flattened for export.
///
/// A specialization provides:
///   using Component = <arithmetic type stored on disk>;
///   static constexpr int components = <values per voxel>;
///   static void write(const T& value, Component* out);  // writes `components` values
///
/// Scalars, fixed-size Eigen vectors/matrices and std::array are supported out
/// of the box. To export a custom type, specialize this template for it.
template <typename T, typename Enable = void>
struct VoxelFieldTraits
{
    static_assert(sizeof(T) == 0,
                  "No VoxelFieldTraits for this voxel type: specialize VoxelFieldTraits<T> "
                  "to describe how to flatten it into components.");
};

// Arithmetic scalars (int, double, uint8_t...). bool is stored as uint8_t,
// which VTK can write.
template <typename T>
struct VoxelFieldTraits<T, std::enable_if_t<std::is_arithmetic_v<T>>>
{
    using Component = std::conditional_t<std::is_same_v<T, bool>, std::uint8_t, T>;
    static constexpr int components = 1;
    static void write(const T& v, Component* out) { out[0] = static_cast<Component>(v); }
};

// Enums, stored as their underlying integer type.
template <typename T>
struct VoxelFieldTraits<T, std::enable_if_t<std::is_enum_v<T>>>
{
    using Component = std::underlying_type_t<T>;
    static constexpr int components = 1;
    static void write(const T& v, Component* out) { out[0] = static_cast<Component>(v); }
};

// Fixed-size Eigen vectors and matrices (Vector3d, Vector3i, Matrix3d...).
// Matrices are flattened row by row, which is the order VTK expects for
// 9-component tensors.
template <typename S, int R, int C, int O, int MR, int MC>
struct VoxelFieldTraits<Eigen::Matrix<S, R, C, O, MR, MC>>
{
    static_assert(R != Eigen::Dynamic && C != Eigen::Dynamic,
                  "Only fixed-size Eigen types can be exported as voxel fields.");
    using Component = typename VoxelFieldTraits<S>::Component;
    static constexpr int components = R * C;
    static void write(const Eigen::Matrix<S, R, C, O, MR, MC>& v, Component* out)
    {
        for (int r = 0; r < R; ++r)
            for (int c = 0; c < C; ++c)
                out[r * C + c] = static_cast<Component>(v(r, c));
    }
};

template <typename S, std::size_t N>
struct VoxelFieldTraits<std::array<S, N>>
{
    using Component = typename VoxelFieldTraits<S>::Component;
    static constexpr int components = static_cast<int>(N);
    static void write(const std::array<S, N>& v, Component* out)
    {
        for (std::size_t n = 0; n < N; ++n)
            out[n] = static_cast<Component>(v[n]);
    }
};
