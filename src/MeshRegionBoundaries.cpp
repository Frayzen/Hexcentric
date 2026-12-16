#include "MeshRegionBoundaries.hpp"

#include "MeshRegion.hpp"
#include "PerVoxel.hpp"

MeshRegionBoundaries::MeshRegionBoundaries(const MeshRegion& region)
    : GridQuadMesh(region.mesh()), region_(region)
{
    const VoxelMesh& mesh = region.mesh();
    PerVoxel<char> inRegion(mesh, 0);
    for (const VoxelId v : region.voxels())
        inRegion[v] = 1;

    for (const VoxelId v : region.voxels())
        for (const Axis axis : allAxes)
            for (const int dir : {-1, +1})
            {
                const VoxelId beyond = mesh.neighbour(v, axis, dir);
                const bool innerFace = beyond != EMPTY_VOXEL && inRegion[beyond];
                if (!innerFace)
                    addCellFace(*this, mesh.position(v), axis, dir,
                                beyond == EMPTY_VOXEL ? Surface : Interface);
            }
}
