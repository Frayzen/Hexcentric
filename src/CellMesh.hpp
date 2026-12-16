#pragma once

#include <Eigen/Geometry>

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>

/// Points, and cells of N points each, every cell carrying an integer group.
///
/// N = 4 gives quads (corners counter-clockwise around the normal), N = 8
/// hexahedra (VTK_HEXAHEDRON order).
template <int N>
class CellMesh
{
public:
    using Vec3 = Eigen::Vector3d;
    using PointId = std::int32_t;
    using CellId = std::int32_t;
    using Cell = std::array<PointId, N>;
    static constexpr int pointsPerCell = N;

    PointId addPoint(const Vec3& position)
    {
        points_.push_back(position);
        return static_cast<PointId>(points_.size() - 1);
    }

    CellId addCell(const Cell& cell, std::int32_t group = 0)
    {
        for (const PointId p : cell)
            assert(p >= 0 && static_cast<std::size_t>(p) < points_.size());
        cells_.push_back(cell);
        groups_.push_back(group);
        return static_cast<CellId>(cells_.size() - 1);
    }

    std::size_t pointCount() const { return points_.size(); }
    std::size_t cellCount() const { return cells_.size(); }
    bool empty() const { return cells_.empty(); }

    const Vec3& point(PointId id) const { return points_[static_cast<std::size_t>(id)]; }
    const Cell& cell(CellId id) const { return cells_[static_cast<std::size_t>(id)]; }
    std::int32_t group(CellId id) const { return groups_[static_cast<std::size_t>(id)]; }

    const std::vector<Vec3>& points() const { return points_; }
    const std::vector<Cell>& cells() const { return cells_; }
    const std::vector<std::int32_t>& groups() const { return groups_; }

    void clear()
    {
        points_.clear();
        cells_.clear();
        groups_.clear();
    }

private:
    std::vector<Vec3> points_;
    std::vector<Cell> cells_;
    std::vector<std::int32_t> groups_;
};

using QuadMesh = CellMesh<4>;
using HexMesh = CellMesh<8>;

/// Normal of quad q, not normalized.
inline Eigen::Vector3d quadNormal(const QuadMesh& mesh, QuadMesh::CellId q)
{
    const QuadMesh::Cell& quad = mesh.cell(q);
    return (mesh.point(quad[1]) - mesh.point(quad[0])).cross(mesh.point(quad[3]) - mesh.point(quad[0]));
}

/// The axis-aligned side (2 * axis + (positive)) that `direction` points to most.
inline int dominantSide(const Eigen::Vector3d& direction)
{
    Eigen::Index axis;
    direction.cwiseAbs().maxCoeff(&axis);
    return static_cast<int>(2 * axis + (direction[axis] > 0 ? 1 : 0));
}
