#pragma once

#include "GridCellMesh.hpp"
#include "MeshRegion.hpp"
#include "PerVoxel.hpp"
#include "VoxelField.hpp"
#include "VoxelMesh.hpp"

#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

/// A cut that cannot be performed. The cutter is left unchanged.
struct CutError : std::runtime_error {
  using std::runtime_error::runtime_error;
};

/// Cuts after which no primary region can be built (see
/// VoxelMeshCutter::dualStructureError). Thrown by cutValid() after undoing
/// the cuts. Not a CutError: trying another cut is not the answer, the run
/// must stop.
struct NoPrimaryRegionError : std::logic_error {
  using std::logic_error::logic_error;
};

/// Primary regions that cannot be built from the dual regions. The previous
/// primary regions, if any, are left unchanged.
struct PrimaryRegionError : std::runtime_error {
  using std::runtime_error::runtime_error;
};

/// Cuts a VoxelMesh into dual regions, and derives the primary regions from
/// them. Every step is described in doc/algorithm.typ.
///
/// Dual regions form a tree rooted at dualRoot(); each cut splits some leaves
/// in two. Across a cut normal to an axis, the region on the -axis side is the
/// parent of the one on the +axis side. Face neighbours stay linked until a
/// cut separates them, so voxels of different dual regions are never linked.
///
/// cut() and computePrimaryRegions() are all-or-nothing: if they throw,
/// nothing has changed. The mesh must outlive the cutter and not be edited.
class VoxelMeshCutter {
public:
  using Index3 = VoxelMesh::Index3;
  using RegionSet = std::set<MeshRegion *>;

  /// Side of a primary region (a box): sideIndex(axis, dir). Unlabelled: a
  /// skin patch whose side could not be found (only in a failed state).
  enum Face : std::int8_t {
    Unlabelled = -1,
    XMinus = 0,
    XPlus = 1,
    YMinus = 2,
    YPlus = 3,
    ZMinus = 4,
    ZPlus = 5,
  };

  /// Edge k of a box joins corner boxEdgeCorner(k) to the corner one step
  /// along axis boxEdgeAxis(k) = k / 4 (corners as in PrimaryRegion::duals).
  static constexpr int boxEdgeAxis(int k) { return k / 4; }
  static constexpr int boxEdgeCorner(int k) {
    // The 4 corners with bit `axis` clear, in increasing order.
    const int axis = k / 4, rank = k % 4;
    const int lowBits = rank & ((1 << axis) - 1);
    return lowBits | ((rank >> axis) << (axis + 1));
  }

  /// The edge of a box between the nodes of two dual regions, duals[1]
  /// being a child of duals[0] along `axis`. Shared by every box having both.
  struct PrimaryEdge {
    std::array<MeshRegion *, 2> duals{};
    Axis axis = Axis::X;
    /// Grid corners (VoxelMesh::cornerIndex) from one node to the other.
    std::vector<VoxelMesh::Index> path;
    /// weights[i]: the cost of the step from path[i] to path[i + 1].
    std::vector<double> weights;
    /// Indices in primaryRegions() of the boxes sharing the edge.
    std::vector<int> primaries;
  };

  /// A box of 8 dual regions around the meeting point of three cuts.
  struct PrimaryRegion {
    std::unique_ptr<MeshRegion> region;
    /// duals[dx + 2 dy + 4 dz]: d = 0 on the -axis side, 1 on the +axis side.
    std::array<MeshRegion *, 8> duals{};
    /// Indices in primaryEdges(); edges[k] joins corners boxEdgeCorner(k)
    /// and boxEdgeCorner(k) + (1 << boxEdgeAxis(k)).
    std::array<int, 12> edges{};
    /// The box side of each quad of region->boundaries().
    std::vector<Face> skinFaces;
  };

  /// One cut of a cutValid() call.
  struct PlannedCut {
    VoxelId seed = EMPTY_VOXEL;
    Axis axis = Axis::X;
  };

  /// A cut added because dual region `dualRegion` (index in dualRegions()
  /// before the cut) had neither a parent nor a child along `cut.axis`.
  struct ImpliedCut {
    PlannedCut cut;
    int dualRegion = -1;
  };

  /// What a dual region looks like to computePrimaryRegions().
  struct DualInfo {
    /// Bounding box: its voxels span the cells [lo, hi).
    Index3 lo, hi;
    /// Grid corner at the middle of the bounding box, rounded down.
    Index3 middle;
    /// Per axis: dual regions across a cut on the -axis side (parents)
    /// and on the +axis side (children).
    std::array<RegionSet, 3> parents, children;
    /// p*: per axis, the middle of the region's zone along it.
    Eigen::Vector3d target = Eigen::Vector3d::Zero();
    /// Of the grid corners most similar to the region's polycube corner, the
    /// one closest to `target`, on the open surface if one of them is.
    Index3 node;
  };

  explicit VoxelMeshCutter(const VoxelMesh &mesh);

  VoxelMeshCutter(const VoxelMeshCutter &) = delete;
  VoxelMeshCutter &operator=(const VoxelMeshCutter &) = delete;

  const VoxelMesh &mesh() const { return mesh_; }

  // --- Cutting ------------------------------------------------------------

  /// Cuts with the plane normal to `axis` through voxel `seed`, then rebuilds
  /// the primary regions (on failure they are left empty and
  /// primaryRegionError() says why). Throws std::invalid_argument for an
  /// invalid seed or axis, and CutError if no link is cut or a dual region
  /// stays connected around the cut. Does not check the dual structure.
  void cut(VoxelId seed, Axis axis);

  /// Applies `cuts` as one transaction: if a cut fails (CutError) or no
  /// primary region can be built from the result (NoPrimaryRegionError, an
  /// all-capitals message), every cut is undone and the error thrown.
  void cutValid(const std::vector<PlannedCut> &cuts);
  void cutValid(VoxelId seed, Axis axis) { cutValid({PlannedCut{seed, axis}}); }

  /// Applies `cuts` like cutValid() (throwing the same errors), calls
  /// `inspect` on the result, then undoes them whatever happens: the cutter is
  /// left as it was.
  void tryCuts(const std::vector<PlannedCut> &cuts, const std::function<void()> &inspect);
  /// Cuts in the middle of every dual region with neither a parent nor a
  /// child along an axis, until there is none (each region and axis tried
  /// once). Returns them in order. No undo, no check.
  std::vector<ImpliedCut> addMissingCuts();
  /// The cuts addMissingCuts() added in the last cutValid() or tryCuts(),
  /// kept after an undo.
  const std::vector<ImpliedCut> &impliedCuts() const { return impliedCuts_; }

  /// Why the dual structure is not valid, or empty if it is: valid means the
  /// primary regions are built and there is at least one. Voxels that the
  /// node split of their dual region gives to a corner of no box
  /// (unclaimedVoxelCount()) are fine: they are flooded into the neighbouring
  /// boxes, distorting them. Every dual region being a corner of a box is
  /// ensured by canCut() (visibility), not checked here.
  std::string dualStructureError() const;

  /// Voxels claimed by no box in the last computePrimaryRegions(), before
  /// they were flooded into the primary regions around them.
  std::size_t unclaimedVoxelCount() const { return primary_.unclaimedVoxels; }

  /// Whether a cut normal to `axis` through voxel `id` is allowed: the voxel
  /// is still linked to a +axis neighbour, visible along both other axes, and
  /// no other cut normal to `axis` is on the same plane with a footprint
  /// overlapping its own. Throws std::invalid_argument for an invalid voxel
  /// or axis.
  bool canCut(VoxelId id, Axis axis) const;
  /// Why canCut() refuses the cut, or empty if it allows it.
  std::string cutRefusal(VoxelId id, Axis axis) const;

  /// A cut normal to an axis makes its surface voxels visible along it, with
  /// the voxels in line with them up to the mesh's boundary.
  bool isVisible(VoxelId id, Axis axis) const { return visibility(id) & (1u << axisIndex(axis)); }
  /// Bit a: visible along axis a.
  std::uint8_t visibility(VoxelId id) const { return dual_.visibility[id]; }

  MeshRegion &dualRoot() { return dualRoot_; }
  const MeshRegion &dualRoot() const { return dualRoot_; }

  /// Leaves of the dual region tree, in tree order. They partition the voxels.
  std::vector<MeshRegion *> dualRegions();
  MeshRegion &dualRegionOf(VoxelId id) const { return *dual_.regionOf[id]; }
  /// Dual regions sharing a voxel face with `region`.
  const RegionSet &dualNeighbours(const MeshRegion &region) const;
  /// Per grid cell: index of its dual region in dualRegions(), or -1.
  VoxelField<std::int32_t> dualRegionField();

  /// The faces cut so far, one quad per cut link, normals along +axis,
  /// grouped by cut index.
  const QuadMesh &cuts() const { return dual_.cuts; }
  int cutCount() const { return static_cast<int>(dual_.cutAxes.size()); }
  /// Grid plane of a cut along its axis: the seed's coordinate + 1.
  VoxelMesh::Index cutPlane(int cut) const { return dual_.cutPlanes[static_cast<std::size_t>(cut)]; }
  Axis cutAxis(int cut) const { return dual_.cutAxes[static_cast<std::size_t>(cut)]; }

  /// Whether voxel `id` is linked to its neighbour one step along `axis` in
  /// direction `dir`. False if there is no neighbour.
  bool isLinked(VoxelId id, Axis axis, int dir) const;
  /// Faces whose link has been cut, as bits sideIndex(axis, dir).
  std::uint8_t cutFaces(VoxelId id) const { return dual_.cutFaces[id]; }

  /// Works without computePrimaryRegions().
  DualInfo dualInfo(const MeshRegion &dual);
  /// DualInfo of every dual region, in dualRegions() order.
  std::vector<DualInfo> dualInfos();

  // --- Primary regions ----------------------------------------------------

  /// Builds the primary regions, their nodes and edges from the dual
  /// regions. Throws PrimaryRegionError if a dual region is the same corner
  /// of two boxes, a node is outside one of its boxes, or two nodes cannot
  /// be joined; previous results are then kept.
  void computePrimaryRegions();

  /// Why the primary regions could not be rebuilt after the last cut, or empty.
  const std::string &primaryRegionError() const { return primaryRegionError_; }

  const std::vector<PrimaryRegion> &primaryRegions() const { return primary_.regions; }
  const std::vector<PrimaryEdge> &primaryEdges() const { return primary_.edges; }

  /// Node of dual region `dual`. Throws std::invalid_argument if it has none.
  const Index3 &node(const MeshRegion &dual) const;

  /// Per grid cell: index of its primary region, or -1.
  VoxelField<std::int32_t> primaryRegionField() const;
  /// Per grid cell: index of the primary region given it by the fill around
  /// the nodes and along the edge paths (before the flood), or -1.
  VoxelField<std::int32_t> claimedPrimaryRegionField() const;
  /// Per grid cell: index of its primary region after the nodes, the edge
  /// paths and the interfaces (before the flood), or -1.
  VoxelField<std::int32_t> interfacePrimaryRegionField() const;

  /// Integer coordinates of each primary region in their adjacency graph:
  /// B is one step along +a from A when B's -a side is A's +a side.
  /// Connected groups are placed side by side along X, one step apart.
  std::vector<Index3> primaryRegionCoordinates() const;

private:
  VoxelField<std::int32_t> asField(const PerVoxel<std::int32_t> &primaryOf) const;
  struct DualStructure {
    PerVoxel<MeshRegion *> regionOf;
    PerVoxel<std::uint8_t> cutFaces;
    PerVoxel<std::uint8_t> visibility;
    std::unordered_map<const MeshRegion *, RegionSet> neighbours;
    GridQuadMesh cuts;
    std::vector<Axis> cutAxes;
    std::vector<VoxelMesh::Index> cutPlanes;
    std::vector<std::set<std::pair<VoxelMesh::Index, VoxelMesh::Index>>> cutFootprints;
  };

  struct PrimaryStructure {
    std::vector<PrimaryRegion> regions;
    std::vector<PrimaryEdge> edges;
    PerVoxel<std::int32_t> primaryOf;
    PerVoxel<std::int32_t> nodeAndEdgePrimaryOf;
    PerVoxel<std::int32_t> interfacePrimaryOf;
    std::unordered_map<const MeshRegion *, Index3> nodes;
    std::size_t unclaimedVoxels = 0;
  };

  struct Split;

  PrimaryStructure noPrimaryRegions() const;

  /// Everything a cut changes, to undo it: cuts only add children to the
  /// leaves, so clearing them restores the tree.
  struct Snapshot {
    std::vector<MeshRegion *> leaves;
    DualStructure dual;
    PrimaryStructure primary;
    std::string primaryError;
  };
  Snapshot takeSnapshot();
  void restore(Snapshot &snapshot);
  /// Applies `cuts`, then (unless they are the first cuts) the missing cuts,
  /// then throws NoPrimaryRegionError if the dual structure is not valid (no
  /// undo).
  void cutAndCheck(const std::vector<PlannedCut> &cuts);
  void rebuildPrimaryRegions();

  std::vector<VoxelId> cutSurface(VoxelId seed, Axis axis) const;
  std::set<std::pair<VoxelMesh::Index, VoxelMesh::Index>> footprint(VoxelId seed, Axis axis) const;
  bool hasNeighbourAcrossCut(const MeshRegion &region, Axis axis, int dir) const;
  VoxelId middleSeed(const MeshRegion &region, Axis axis) const;
  std::vector<Split> createSplitsFromSurface(const std::vector<VoxelId> &surface, Axis axis) const;
  void floodFillEachSideOfSplits(std::vector<Split> &splits, Axis axis,
                                 const std::string &where) const;
  void createDualCut(const std::vector<Split> &splits, Axis axis);
  std::vector<MeshRegion *> replaceSplitRegions(std::vector<Split> &splits);
  void updateRegionConnectivity(const std::vector<MeshRegion *> &created);
  void markVisible(const std::vector<VoxelId> &surface, Axis axis);

  const VoxelMesh &mesh_;
  MeshRegion dualRoot_;
  DualStructure dual_;
  PrimaryStructure primary_;
  std::string primaryRegionError_;
  std::vector<ImpliedCut> impliedCuts_;
};
