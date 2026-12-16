#pragma once

#include "QuadMesh.hpp"
#include "VoxelMesh.hpp"

#include <cstdint>
#include <vector>

class MeshRegion;

/// The skin of a MeshRegion: every voxel face separating the region from the
/// outside, as quads with normals pointing out of the region.
///
/// Each quad's group tells what lies beyond the face (see Kind): nothing (the
/// mesh's outer surface), or a voxel of the mesh that is not in the region
/// (an interface with another region).
///
/// Usually obtained through MeshRegion::boundaries(). The region must outlive
/// its boundaries.
class MeshRegionBoundaries : public QuadMesh
{
public:
    /// Quad groups.
    enum Kind : std::int32_t
    {
        Surface = 0,   // beyond the face: empty cell or outside the grid
        Interface = 1, // beyond the face: a voxel of the mesh outside the region
    };

    /// Builds the skin of `region`.
    explicit MeshRegionBoundaries(const MeshRegion& region);

    const MeshRegion& region() const { return region_; }

    /// Grid corner (VoxelMesh::cornerIndex) of point p.
    VoxelMesh::Index pointCorner(PointId p) const { return pointCorners_[static_cast<std::size_t>(p)]; }
    const std::vector<VoxelMesh::Index>& pointCorners() const { return pointCorners_; }

private:
    const MeshRegion& region_;
    std::vector<VoxelMesh::Index> pointCorners_; // per point
};
