#pragma once

#include "MeshRegion.hpp"
#include "QuadMesh.hpp"
#include "VoxelField.hpp"
#include "VoxelMesh.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

/// A cut that cannot be performed (it would not split anything, or would not
/// separate a region). The cutter is left unchanged.
struct CutError : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

/// A cut that would leave the dual structure invalid (see
/// VoxelMeshCutter::dualStructureError). cutValid() throws it after undoing
/// the cuts.
struct InvalidCutError : CutError
{
    using CutError::CutError;
};

/// Primary regions that cannot be built consistently from the dual regions.
/// The previous primary regions, if any, are left unchanged.
struct PrimaryRegionError : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

/// Cuts through a VoxelMesh to build dual regions, then derives the primary
/// regions from them.
///
/// Dual regions
/// ------------
/// Cuts split the mesh into dual regions. They form a tree rooted at
/// dualRoot(), which holds every voxel; each cut splits some leaves in two
/// children. The leaves (dualRegions()) partition the mesh's voxels.
///
/// Along each axis, dual regions are ordered by the cuts between them: across
/// a cut normal to `axis`, the region on the -axis side is the parent of the
/// one on the +axis side, its child.
///
/// Two kinds of adjacency are maintained:
///   - voxel links: face neighbours stay linked until a cut separates them.
///     Voxels of different dual regions are never linked.
///   - dual adjacency: dual regions sharing at least one voxel face.
///
/// Visibility: each voxel has one flag per axis. A cut normal to `axis`
/// makes every voxel of its cut surface visible along `axis`, together with
/// the voxels in line with them along `axis` (both ways, up to the mesh's
/// boundary). canCut() tells which cuts are allowed from it.
///
/// The faces cut so far are collected in a QuadMesh, one quad per cut link,
/// grouped by cut (group = index of the successful cut that created it).
///
/// Primary regions
/// ---------------
/// computePrimaryRegions() builds them from the dual regions: one per box of 8
/// dual regions around the meeting point of three cuts, and one node (grid
/// corner) per dual region. See computePrimaryRegions().
///
/// Errors
/// ------
/// cut() and computePrimaryRegions() are all-or-nothing: if they throw,
/// nothing has changed, so the current regions can still be used or exported.
///
/// The mesh must outlive the cutter, and must not be edited while it exists.
class VoxelMeshCutter
{
public:
    using Index3 = VoxelMesh::Index3;
    using RegionSet = std::set<MeshRegion*>;

    /// Side of a primary region (a box): 2 * axis + (side is +axis).
    enum Face : std::int8_t
    {
        XMinus = 0,
        XPlus = 1,
        YMinus = 2,
        YPlus = 3,
        ZMinus = 4,
        ZPlus = 5,
    };

    /// Edge k of a box joins corner boxEdgeCorner(k) to the corner one step
    /// along axis boxEdgeAxis(k) = k / 4 (see PrimaryRegion::duals).
    static constexpr int boxEdgeAxis(int k) { return k / 4; }
    static constexpr int boxEdgeCorner(int k)
    {
        // The 4 corners with bit `axis` clear, in increasing order.
        const int a = k / 4, j = k % 4;
        const int low = j & ((1 << a) - 1);
        return low | ((j >> a) << (a + 1));
    }

    /// A box edge between the nodes of two dual regions, one the child of the
    /// other along `axis`. Shared by every primary region having both duals as
    /// neighbouring corners.
    struct PrimaryEdge
    {
        /// duals[1] is a child of duals[0] along `axis`.
        std::array<MeshRegion*, 2> duals{};
        Axis axis = Axis::X;
        /// Grid corners (VoxelMesh::cornerIndex) from node(duals[0]) to
        /// node(duals[1]), consecutive corners joined by a grid edge.
        std::vector<VoxelMesh::Index> path;
        /// Primary regions sharing the edge (indices in primaryRegions()).
        std::vector<int> primaries;
    };

    /// A primary region: the box made of 8 dual regions around the meeting
    /// point of three cuts, one normal to each axis.
    struct PrimaryRegion
    {
        /// Its voxels: a piece of each of its dual regions.
        std::unique_ptr<MeshRegion> region;
        /// Its dual regions, at the box's corners: duals[dx + 2 * dy + 4 * dz],
        /// where d = 0 is the -axis side of the box and d = 1 the +axis side.
        /// duals[c + (1 << a)] is a child of duals[c] along axis a.
        std::array<MeshRegion*, 8> duals{};
        /// Its 12 edges, as indices in primaryEdges(): edges[k] joins corners
        /// boxEdgeCorner(k) and boxEdgeCorner(k) + (1 << boxEdgeAxis(k)).
        std::array<int, 12> edges{};
        /// Per quad of region->boundaries(): the box side it belongs to.
        std::vector<Face> skinFaces;
    };

    explicit VoxelMeshCutter(const VoxelMesh& mesh);

    // Regions are referenced by address: the cutter stays in place.
    VoxelMeshCutter(const VoxelMeshCutter&) = delete;
    VoxelMeshCutter& operator=(const VoxelMeshCutter&) = delete;

    const VoxelMesh& mesh() const { return mesh_; }

    // --- Cutting: dual regions ----------------------------------------------

    /// Cuts the mesh with the plane normal to `axis` through voxel `seed`.
    ///
    /// 1. A 2D flood from `seed`, over face neighbours in that plane, finds
    ///    the cut surface. It follows the mesh's geometry, so it crosses
    ///    dual region boundaries and earlier cuts.
    /// 2. The cut separates the surface from the next layer along `axis`: each
    ///    surface voxel loses its link to its +axis neighbour.
    /// 3. Each dual region where links were cut is split into two children:
    ///    the side of the surface (first child) and the side beyond it
    ///    (second child). A side may itself have several connected parts.
    /// 4. Dual adjacency is updated, and the cut faces are added to cuts().
    /// 5. Visibility: each surface voxel, and every voxel in line with it
    ///    along `axis` (stopping at empty cells), becomes visible along `axis`.
    ///
    /// Then the primary regions are brought up to date with the new dual
    /// regions (computePrimaryRegions()). If that fails the cut is kept, the
    /// primary regions are left empty and primaryRegionError() says why.
    ///
    /// Throws std::invalid_argument for an invalid seed or axis, and CutError
    /// if no link is cut or if a dual region is not separated by the cut (it
    /// stays connected around it). On throw, the cutter is unchanged.
    ///
    /// cut() does not check that the dual structure stays valid: building it
    /// up cut by cut goes through invalid states (one cut alone closes no
    /// box). Use cutValid() to only allow valid results.
    void cut(VoxelId seed, Axis axis);

    /// One cut of a cutValid() call.
    struct PlannedCut
    {
        VoxelId seed = EMPTY_VOXEL;
        Axis axis = Axis::X;
    };

    /// Applies `cuts` in order, as one transaction: the result must be a valid
    /// dual structure (dualStructureError() empty). If a cut fails, or the
    /// result is invalid, every cut of the call is undone (the cutter is
    /// exactly as before) and the error is rethrown: CutError (or
    /// std::invalid_argument) from cut(), or InvalidCutError.
    ///
    /// The first cut of a mesh needs 3 cuts at once (one per axis) to close
    /// a box; later cuts can be valid one at a time.
    void cutValid(const std::vector<PlannedCut>& cuts);
    void cutValid(VoxelId seed, Axis axis) { cutValid({PlannedCut{seed, axis}}); }

    /// Why the current dual structure is not valid, or empty if it is. Valid
    /// means: the primary regions are built (no primaryRegionError()), there
    /// is at least one, and every voxel is claimed by a box
    /// (unclaimedVoxelCount() == 0), so every dual region is a corner of some
    /// box and no piece of a split region is left out.
    std::string dualStructureError() const;

    /// Voxels claimed by no box in the last computePrimaryRegions(), before
    /// they were flooded into the primary regions around them.
    std::size_t unclaimedVoxelCount() const { return unclaimedVoxels_; }

    /// Whether a cut normal to `axis` through voxel `id` is allowed: the voxel
    /// must have a neighbour one step along +axis, still linked to it (the
    /// link the cut would separate), and be visible along both other axes.
    /// Does not check that cut() would succeed. Throws std::invalid_argument for an invalid voxel or axis.
    bool canCut(VoxelId id, Axis axis) const;

    /// Whether voxel `id` is visible along `axis` (see the class notes).
    bool isVisible(VoxelId id, Axis axis) const
    {
        return visibility_[static_cast<std::size_t>(id)] & (1u << static_cast<unsigned>(axis));
    }
    /// Visibility of voxel `id`, one bit per axis (bit a: visible along a).
    std::uint8_t visibility(VoxelId id) const { return visibility_[static_cast<std::size_t>(id)]; }

    /// Root of the dual region tree: every voxel of the mesh.
    MeshRegion& dualRoot() { return dualRoot_; }
    const MeshRegion& dualRoot() const { return dualRoot_; }

    /// Current dual regions (leaves of the tree), in tree order. They
    /// partition the voxels.
    std::vector<MeshRegion*> dualRegions();

    /// Dual region holding voxel `id`.
    MeshRegion& dualRegionOf(VoxelId id) const;

    /// Dual regions sharing a voxel face with dual region `region`.
    const RegionSet& dualNeighbours(const MeshRegion& region) const;

    /// Per grid cell: index of its dual region in dualRegions() order, or -1
    /// for empty cells.
    VoxelField<std::int32_t> dualRegionField();

    /// The faces cut so far, one quad per cut link. Quad normals point along
    /// +axis; quad groups are cut indices.
    const QuadMesh& cuts() const { return cuts_; }

    /// Number of successful cuts so far.
    int cutCount() const { return cutCount_; }

    /// Whether voxel `id` is still linked to its neighbour one step along
    /// `axis` in direction `dir` (+1 or -1). False if there is no neighbour.
    bool isLinked(VoxelId id, Axis axis, int dir) const;

    /// What a dual region looks like to computePrimaryRegions().
    struct DualInfo
    {
        /// Bounding box, in grid corners: its voxels span [lo, hi).
        Index3 lo, hi;
        /// Grid corner at the middle of the bounding box (rounded down). Node
        /// targets use it.
        Index3 middle;
        /// Per axis: the dual regions across a cut on the -axis side
        /// (parents) and on the +axis side (children).
        std::array<RegionSet, 3> parents, children;
        /// Where the node should be (see computePrimaryRegions(), step 3).
        Index3 target;
        /// The grid corner of the region's voxels closest to `target`, among
        /// those touching the region on both sides of every axis where it has
        /// a parent and a child (see computePrimaryRegions(), step 3).
        Index3 node;
    };

    /// Computes the DualInfo of dual region `dual`. Unlike node(), works
    /// without computePrimaryRegions().
    DualInfo dualInfo(const MeshRegion& dual) const;

    /// Faces of voxel `id` whose link has been cut, as bits 2 * axis + (dir > 0).
    std::uint8_t cutFaces(VoxelId id) const { return cutFaces_[static_cast<std::size_t>(id)]; }

    /// Axis of successful cut `i` (the group of its quads in cuts()).
    Axis cutAxis(int i) const { return cutAxes_[static_cast<std::size_t>(i)]; }

    // --- Primary regions ----------------------------------------------------

    /// Builds the primary regions and the nodes from the current dual regions.
    ///
    /// 1. Boxes: a dual region R with a child along each axis (A along X, B
    ///    along Y, C along Z) forms a box when those children close up: A and
    ///    B share a child AB, A and C share AC, B and C share BC, and AB, AC
    ///    and BC share a child ABC. Each box of 8 distinct dual regions gives
    ///    a primary region.
    /// 2. Voxels: a dual region belongs to up to 8 boxes, one per corner it
    ///    can be. On each axis where it is the -side corner of some box and
    ///    the +side corner of another, it is split by the plane through its
    ///    node (step 3): the lower half goes to the boxes on its parent side,
    ///    the upper half to those on its child side. So the node touches
    ///    every piece. Each resulting piece goes
    ///    to the box claiming it. Voxels claimed by no box are then flooded
    ///    from the claimed ones (breadth first, face neighbours): first within
    ///    their dual region, then across dual regions, so a dual region that
    ///    is a corner of no box joins the primary region reaching it first.
    ///    Only voxels no primary region can reach belong to none. Their count
    ///    is unclaimedVoxelCount(); cutValid() never leaves any.
    /// 3. Nodes: each dual region gets the grid corner, among its voxels'
    ///    corners, closest to a target. On axes where the region has both a
    ///    parent and a child (so may be split through its node), the corner
    ///    must touch the region's voxels on both sides, in every combination
    ///    of sides of those axes: the node is then in every piece of the
    ///    split. On each axis the target is the middle
    ///    of the region's bounding box if it has both a parent and a child
    ///    (or neither) along that axis, the side away from the child if it
    ///    has only a child, the side away from the parent if it has only a
    ///    parent. So nodes sit on the mesh boundary where the region does.
    /// 4. Check: each node must be in every primary region containing its dual
    ///    region (a corner of one of the primary region's voxels).
    /// 5. Edges: each pair of neighbouring corners of a box is joined by a
    ///    cheapest path along grid edges, from one node to the other. The path
    ///    may only use grid edges lying on the boundary between all the
    ///    primary regions sharing the edge: each of them must own some, but
    ///    not all, of the 4 voxels around every grid edge of the path. For an
    ///    inner edge that is the line where its 4 primary regions meet; on a
    ///    face, where its 2 primary regions meet. A grid edge costs 1, or
    ///    1 - sharpEdgeBonus() along a sharp edge of the mesh's surface
    ///    (VoxelMesh::isSharpEdge), so paths prefer to follow creases.
    /// 6. Sides: each primary region's skin is split by its 12 edge paths into
    ///    patches (a flood over the skin quads that never crosses a path).
    ///    Each patch gets the box side whose 4 edges best match the edges
    ///    bordering it, ties broken by the patch's quad normals.
    ///
    /// Throws PrimaryRegionError if a dual region is the same corner of two
    /// boxes, if the node check fails, or if two nodes cannot be joined. On
    /// throw, previous results are kept.
    void computePrimaryRegions();

    /// How much cheaper a sharp grid edge is for edge paths (step 5 of
    /// computePrimaryRegions()), in [0, 1). 0 ignores sharpness. With a
    /// bonus b, a path following n sharp edges may be up to b * n steps
    /// longer than the shortest one. Default 0.05: mostly a tie-break.
    double sharpEdgeBonus() const { return sharpEdgeBonus_; }
    /// Throws std::invalid_argument if `bonus` is not in [0, 1).
    void setSharpEdgeBonus(double bonus);

    /// Why the primary regions could not be updated after the last cut, or
    /// empty if they were (also cleared by a successful
    /// computePrimaryRegions()).
    const std::string& primaryRegionError() const { return primaryRegionError_; }

    /// Primary regions from the last computePrimaryRegions().
    const std::vector<PrimaryRegion>& primaryRegions() const { return primaryRegions_; }

    /// Edges of the primary regions from the last computePrimaryRegions().
    const std::vector<PrimaryEdge>& primaryEdges() const { return primaryEdges_; }

    /// Node of dual region `dual` (a grid corner, see VoxelMesh::cornerPosition)
    /// from the last computePrimaryRegions(). Throws std::invalid_argument if
    /// `dual` has none.
    const Index3& node(const MeshRegion& dual) const;

    /// Per grid cell: index of its primary region, or -1 (empty cell, or voxel
    /// in no primary region).
    VoxelField<std::int32_t> primaryRegionField() const;

    /// Integer coordinates of each primary region in their adjacency graph:
    /// region B is one step along +a from region A when B's -a side is A's +a
    /// side (the same 4 dual regions). Each connected group of regions is laid
    /// out from its first region at (0, 0, 0); groups are then placed side
    /// by side along X, one step apart. Regions are visited breadth first;
    /// if the graph is not a grid, two regions may get the same coordinates.
    std::vector<Index3> primaryRegionCoordinates() const;

private:
    /// Bit of a face in cutFaces_: 2 * axis + (dir > 0).
    static std::uint8_t faceBit(Axis axis, int dir);

    /// Adds the quad between voxel `low` and its +axis neighbour to cuts_.
    void addCutFace(VoxelId low, Axis axis);
    /// Point of cuts_ at grid corner c, created on first use.
    QuadMesh::PointId cornerPoint(const Index3& c);

    const VoxelMesh& mesh_;
    MeshRegion dualRoot_;

    std::vector<MeshRegion*> dualRegionOf_; // per voxel: its dual region
    std::vector<std::uint8_t> cutFaces_;    // per voxel: faces whose link is cut
    std::vector<std::uint8_t> visibility_;  // per voxel: bit a = visible along axis a
    std::unordered_map<const MeshRegion*, RegionSet> dualNeighbours_;

    QuadMesh cuts_;
    std::unordered_map<VoxelMesh::Index, QuadMesh::PointId> cornerPoints_; // grid corner -> point
    int cutCount_ = 0;
    std::vector<Axis> cutAxes_; // per successful cut

    double sharpEdgeBonus_ = 0.05;
    std::string primaryRegionError_;
    std::size_t unclaimedVoxels_ = 0;

    std::vector<PrimaryRegion> primaryRegions_;
    std::vector<PrimaryEdge> primaryEdges_;
    std::vector<std::int32_t> primaryOf_; // per voxel: primary region index, or -1
    std::unordered_map<const MeshRegion*, Index3> nodes_; // dual region -> node
};
