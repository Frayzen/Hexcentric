#pragma once

#include "CellMesh.hpp"
#include "VoxelMesh.hpp"

#include <unordered_map>
#include <vector>

/// A CellMesh whose points are grid corners of a VoxelMesh, each corner being
/// a single point shared by the cells around it.
template <int N>
class GridCellMesh : public CellMesh<N>
{
public:
    using Index = VoxelMesh::Index;
    using Index3 = VoxelMesh::Index3;
    using PointId = typename CellMesh<N>::PointId;

    static constexpr PointId noPoint = -1;

    explicit GridCellMesh(const VoxelMesh& grid)
        : grid_(&grid)
    {
    }

    const VoxelMesh& grid() const { return *grid_; }

    /// The point at grid corner `corner`, added on first use.
    PointId cornerPoint(const Index3& corner)
    {
        const Index index = grid_->cornerIndex(corner);
        const auto [it, inserted] = pointOfCorner_.try_emplace(index, static_cast<PointId>(this->pointCount()));
        if (inserted)
        {
            this->addPoint(grid_->cornerPosition(corner));
            pointCorners_.push_back(index);
        }
        return it->second;
    }

    /// The point at the grid corner with index `cornerIndex`, or noPoint.
    PointId findCornerPoint(Index cornerIndex) const
    {
        const auto it = pointOfCorner_.find(cornerIndex);
        return it == pointOfCorner_.end() ? noPoint : it->second;
    }

    /// Grid corner (VoxelMesh::cornerIndex) of each point.
    Index pointCorner(PointId p) const { return pointCorners_[static_cast<std::size_t>(p)]; }
    const std::vector<Index>& pointCorners() const { return pointCorners_; }

private:
    const VoxelMesh* grid_;
    std::unordered_map<Index, PointId> pointOfCorner_;
    std::vector<Index> pointCorners_;
};

using GridQuadMesh = GridCellMesh<4>;
using GridHexMesh = GridCellMesh<8>;

/// Adds the face of cell ijk on the `dir` side of `axis`, its normal pointing
/// out of the cell.
inline QuadMesh::CellId addCellFace(GridQuadMesh& mesh, const VoxelMesh::Index3& ijk, Axis axis,
                                    int dir, std::int32_t group)
{
    const auto corners = VoxelMesh::faceCorners(ijk, axis, dir);
    return mesh.addCell({mesh.cornerPoint(corners[0]), mesh.cornerPoint(corners[1]),
                         mesh.cornerPoint(corners[2]), mesh.cornerPoint(corners[3])},
                        group);
}

/// One hexahedron per voxel of `voxels`, in that order, grouped by voxel id.
inline GridHexMesh voxelHexahedra(const VoxelMesh& mesh, const std::vector<VoxelId>& voxels)
{
    GridHexMesh hexahedra(mesh);
    for (const VoxelId v : voxels)
    {
        HexMesh::Cell hex;
        for (int i = 0; i < 8; ++i)
            hex[i] = hexahedra.cornerPoint(mesh.position(v) + VoxelMesh::hexCornerOffset(i));
        hexahedra.addCell(hex, v);
    }
    return hexahedra;
}
