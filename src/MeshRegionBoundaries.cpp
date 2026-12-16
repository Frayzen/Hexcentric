#include "MeshRegionBoundaries.hpp"

#include "MeshRegion.hpp"

#include <unordered_map>
#include <vector>

MeshRegionBoundaries::MeshRegionBoundaries(const MeshRegion& region)
    : region_(region)
{
    using Index = VoxelMesh::Index;
    using Index3 = VoxelMesh::Index3;

    const VoxelMesh& mesh = region.mesh();

    std::vector<char> inRegion(static_cast<std::size_t>(mesh.voxelCount()), 0);
    for (const VoxelId v : region.voxels())
        inRegion[static_cast<std::size_t>(v)] = 1;

    // Grid corners are shared between faces: each one becomes a single point.
    std::unordered_map<Index, PointId> pointOf;
    auto point = [&](const Index3& c) {
        auto [it, inserted] = pointOf.try_emplace(mesh.cornerIndex(c), 0);
        if (inserted)
        {
            it->second = addPoint(mesh.cornerPosition(c));
            pointCorners_.push_back(mesh.cornerIndex(c));
        }
        return it->second;
    };

    for (const VoxelId v : region.voxels())
    {
        const Index3& ijk = mesh.position(v);
        for (const Axis axis : {Axis::X, Axis::Y, Axis::Z})
            for (const int dir : {-1, +1})
            {
                const VoxelId n = mesh.neighbour(v, axis, dir);
                if (n != EMPTY_VOXEL && inRegion[static_cast<std::size_t>(n)])
                    continue; // inner face

                const auto c = VoxelMesh::faceCorners(ijk, axis, dir);
                addQuad({point(c[0]), point(c[1]), point(c[2]), point(c[3])},
                        n == EMPTY_VOXEL ? Surface : Interface);
            }
    }
}
