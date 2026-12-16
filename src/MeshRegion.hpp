#pragma once

#include "MeshRegionBoundaries.hpp"
#include "VoxelMesh.hpp"

#include <cassert>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

/// A set of voxels of a VoxelMesh, with any number of child regions.
///
/// Regions form a tree: each region owns its children. All regions of a tree
/// refer to the same mesh, which must outlive them.
///
/// boundaries() gives the region's skin, computed on first use and kept until
/// the voxels are edited.
///
///     MeshRegion root(mesh, flooder.flood(seed));
///     MeshRegion& part = root.addChild({id0, id1, id2});
class MeshRegion
{
public:
    using Children = std::vector<std::unique_ptr<MeshRegion>>;

    explicit MeshRegion(const VoxelMesh& mesh, std::vector<VoxelId> voxels = {})
        : mesh_(mesh), voxels_(std::move(voxels))
    {
    }

    // Regions are owned in place by their parent: no copies.
    MeshRegion(const MeshRegion&) = delete;
    MeshRegion& operator=(const MeshRegion&) = delete;
    /// The skin is dropped (it refers to the moved-from region) and rebuilt
    /// on demand.
    MeshRegion(MeshRegion&& other) noexcept
        : mesh_(other.mesh_),
          voxels_(std::move(other.voxels_)),
          children_(std::move(other.children_))
    {
        other.boundaries_.reset();
    }
    MeshRegion& operator=(MeshRegion&&) = delete; // the mesh reference can't be reseated

    const VoxelMesh& mesh() const { return mesh_; }

    // --- Voxels -------------------------------------------------------------

    /// Editable voxels. Drops the cached boundaries, so get this reference
    /// again after calling boundaries().
    std::vector<VoxelId>& voxels()
    {
        boundaries_.reset();
        return voxels_;
    }
    const std::vector<VoxelId>& voxels() const { return voxels_; }

    std::size_t size() const { return voxels_.size(); }
    bool empty() const { return voxels_.empty(); }

    // --- Boundaries ---------------------------------------------------------

    /// The region's skin. Computed on first call, then cached.
    const MeshRegionBoundaries& boundaries() const
    {
        if (!boundaries_)
            boundaries_ = std::make_unique<MeshRegionBoundaries>(*this);
        return *boundaries_;
    }

    // --- Children -----------------------------------------------------------

    /// Creates a child region on the same mesh and returns it.
    MeshRegion& addChild(std::vector<VoxelId> voxels = {})
    {
        children_.push_back(std::make_unique<MeshRegion>(mesh_, std::move(voxels)));
        return *children_.back();
    }

    const Children& children() const { return children_; }
    std::size_t childCount() const { return children_.size(); }
    bool isLeaf() const { return children_.empty(); }

    MeshRegion& child(std::size_t i)
    {
        assert(i < children_.size());
        return *children_[i];
    }
    const MeshRegion& child(std::size_t i) const
    {
        assert(i < children_.size());
        return *children_[i];
    }

    void removeChild(std::size_t i)
    {
        assert(i < children_.size());
        children_.erase(children_.begin() + static_cast<std::ptrdiff_t>(i));
    }
    void clearChildren() { children_.clear(); }

private:
    const VoxelMesh& mesh_;
    std::vector<VoxelId> voxels_;
    Children children_;
    mutable std::unique_ptr<MeshRegionBoundaries> boundaries_; // cache
};
