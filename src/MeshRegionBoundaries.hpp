#pragma once

#include "GridCellMesh.hpp"

#include <cstdint>

class MeshRegion;

/// The skin of a MeshRegion: every voxel face separating the region from the
/// outside, as quads whose normals point out of the region. A quad's group is
/// its Kind. Usually obtained through MeshRegion::boundaries(); the region
/// must outlive it.
class MeshRegionBoundaries : public GridQuadMesh
{
public:
    enum Kind : std::int32_t
    {
        Surface = 0,   // beyond the face: an empty cell or the grid's edge
        Interface = 1, // beyond the face: a voxel outside the region
    };

    explicit MeshRegionBoundaries(const MeshRegion& region);

    const MeshRegion& region() const { return region_; }

private:
    const MeshRegion& region_;
};
