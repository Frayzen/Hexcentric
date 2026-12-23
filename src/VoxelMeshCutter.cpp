#include "VoxelMeshCutter.hpp"

#include "Flooder.hpp"

#include <cstdlib>
#include <cassert>
#include <cctype>
#include <limits>
#include <numeric>
#include <utility>

namespace {

using Index3 = VoxelMesh::Index3;

std::vector<VoxelId> allVoxels(const VoxelMesh &mesh) {
  std::vector<VoxelId> ids(static_cast<std::size_t>(mesh.voxelCount()));
  std::iota(ids.begin(), ids.end(), VoxelId{0});
  return ids;
}

void checkVoxel(const VoxelMesh &mesh, VoxelId id, const std::string &caller) {
  if (!mesh.isValid(id))
    throw std::invalid_argument("VoxelMeshCutter::" + caller + ": invalid voxel " +
                                std::to_string(id));
}

template <typename Set> bool overlaps(const Set &a, const Set &b) {
  for (const auto &cell : a)
    if (b.count(cell))
      return true;
  return false;
}

void checkAxis(Axis axis, const std::string &caller) {
  if (!isValidAxis(axis))
    throw std::invalid_argument("VoxelMeshCutter::" + caller + ": invalid axis " +
                                std::to_string(axisIndex(axis)));
}

std::string toUpper(std::string text) {
  for (char &c : text)
    c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  return text;
}

std::uint8_t faceBit(Axis axis, int dir) {
  return static_cast<std::uint8_t>(1u << sideIndex(axis, dir));
}

/// The axis and direction of a face-neighbour offset.
std::pair<Axis, int> faceOf(const Index3 &offset) {
  for (const Axis axis : allAxes)
    if (offset[axisIndex(axis)] != 0)
      return {axis, static_cast<int>(offset[axisIndex(axis)])};
  assert(false && "offset is not a face offset");
  return {Axis::X, 0};
}

} // namespace

/// A dual region the cut goes through, and its two sides.
struct VoxelMeshCutter::Split {
  MeshRegion *region = nullptr;
  std::vector<VoxelId> lowSeeds;  // surface voxels whose +axis link is cut
  std::vector<VoxelId> highSeeds; // their +axis neighbours
  std::vector<VoxelId> low;       // side of the surface
  std::vector<VoxelId> high;      // side beyond it
};

VoxelMeshCutter::VoxelMeshCutter(const VoxelMesh &mesh)
    : mesh_(mesh), dualRoot_(mesh, allVoxels(mesh)), dual_{PerVoxel<MeshRegion *>(mesh, &dualRoot_),
                                                           PerVoxel<std::uint8_t>(mesh, 0),
                                                           PerVoxel<std::uint8_t>(mesh, 0),
                                                           {},
                                                           GridQuadMesh(mesh),
                                                           {}},
      primary_(noPrimaryRegions()) {
  dual_.neighbours[&dualRoot_];
}

VoxelMeshCutter::PrimaryStructure VoxelMeshCutter::noPrimaryRegions() const {
  PrimaryStructure none;
  none.primaryOf = PerVoxel<std::int32_t>(mesh_, -1);
  none.claimedPrimaryOf = PerVoxel<std::int32_t>(mesh_, -1);
  return none;
}

bool VoxelMeshCutter::isLinked(VoxelId id, Axis axis, int dir) const {
  assert(mesh_.isValid(id));
  return mesh_.neighbour(id, axis, dir) != EMPTY_VOXEL &&
         !(dual_.cutFaces[id] & faceBit(axis, dir));
}

bool VoxelMeshCutter::canCut(VoxelId id, Axis axis) const { return cutRefusal(id, axis).empty(); }

std::string VoxelMeshCutter::cutRefusal(VoxelId id, Axis axis) const {
  checkVoxel(mesh_, id, "canCut");
  checkAxis(axis, "canCut");
  if (!isLinked(id, axis, +1))
    return std::string("the seed is not linked to its +") + axisName(axis) + " neighbour";
  const unsigned otherAxes = 7u & ~(1u << axisIndex(axis));
  if ((visibility(id) & otherAxes) != otherAxes)
    return "the seed does not see a cut along every other axis";
  const VoxelMesh::Index plane = mesh_.position(id)[axisIndex(axis)] + 1;
  std::set<std::pair<VoxelMesh::Index, VoxelMesh::Index>> planned;
  for (int cut = 0; cut < cutCount(); ++cut) {
    if (cutAxis(cut) != axis || std::abs(plane - cutPlane(cut)) > 1)
      continue;
    if (planned.empty())
      planned = footprint(id, axis);
    if (overlaps(planned, dual_.cutFootprints[static_cast<std::size_t>(cut)]))
      return std::string("its plane ") + axisName(axis) + " = " + std::to_string(plane) + " is " +
             std::to_string(std::abs(plane - cutPlane(cut))) + " voxel(s) from cut " +
             std::to_string(cut) + " (" + axisName(axis) + " = " + std::to_string(cutPlane(cut)) +
             ") and they overlap along " + axisName(axis);
  }
  return {};
}

const VoxelMeshCutter::RegionSet &VoxelMeshCutter::dualNeighbours(const MeshRegion &region) const {
  const auto it = dual_.neighbours.find(&region);
  if (it == dual_.neighbours.end())
    throw std::invalid_argument("VoxelMeshCutter::dualNeighbours: not a dual region");
  return it->second;
}

std::vector<MeshRegion *> VoxelMeshCutter::dualRegions() {
  std::vector<MeshRegion *> leaves;
  std::vector<MeshRegion *> pending{&dualRoot_};
  while (!pending.empty()) {
    MeshRegion *region = pending.back();
    pending.pop_back();
    if (region->isLeaf())
      leaves.push_back(region);
    for (auto child = region->children().rbegin(); child != region->children().rend(); ++child)
      pending.push_back(child->get());
  }
  return leaves;
}

VoxelField<std::int32_t> VoxelMeshCutter::dualRegionField() {
  VoxelField<std::int32_t> field(mesh_, -1);
  const std::vector<MeshRegion *> regions = dualRegions();
  for (std::size_t r = 0; r < regions.size(); ++r)
    for (const VoxelId v : regions[r]->voxels())
      field(mesh_.position(v)) = static_cast<std::int32_t>(r);
  return field;
}

// =============================================================================
// Cutting
// =============================================================================

void VoxelMeshCutter::cut(VoxelId seed, Axis axis) {
  checkVoxel(mesh_, seed, "cut");
  checkAxis(axis, "cut");
  const std::string where = "cut at voxel " + std::to_string(seed) + " along " + axisName(axis);

  // floo fill the surface in the mesh
  const std::vector<VoxelId> surface = cutSurface(seed, axis);
  auto cutFootprint = footprint(seed, axis);
  // definition of the splits with a set of voxel above and under the surface for each region
  std::vector<Split> splits = createSplitsFromSurface(surface, axis);
  if (splits.empty())
    throw CutError(where + ": no link to cut (mesh boundary or already cut)");
  // compute voxels belonging to each side of each splits
  floodFillEachSideOfSplits(splits, axis, where);
  // updates the dual_.cut and the cut bit mask of the faces
  createDualCut(splits, axis);
  updateRegionConnectivity(replaceSplitRegions(splits));
  markVisible(surface, axis);
  dual_.cutAxes.push_back(axis);
  dual_.cutPlanes.push_back(mesh_.position(seed)[axisIndex(axis)] + 1);
  dual_.cutFootprints.push_back(std::move(cutFootprint));
  rebuildPrimaryRegions();
}

std::vector<VoxelId> VoxelMeshCutter::cutSurface(VoxelId seed, Axis axis) const {
  Flooder<VoxelMesh> flooder(mesh_);
  flooder.setNeighbourhood(voxelNeighbourhood(Connectivity::Face, allAxesExcept(axis)));
  return flooder.flood(seed);
}

std::set<std::pair<VoxelMesh::Index, VoxelMesh::Index>>
VoxelMeshCutter::footprint(VoxelId seed, Axis axis) const {
  std::set<std::pair<VoxelMesh::Index, VoxelMesh::Index>> cells;
  const int a = axisIndex(axis);
  for (const VoxelId v : cutSurface(seed, axis))
    if (isLinked(v, axis, +1)) {
      const Index3 p = mesh_.position(v);
      cells.emplace(p[(a + 1) % 3], p[(a + 2) % 3]);
    }
  return cells;
}

std::vector<VoxelMeshCutter::Split>
VoxelMeshCutter::createSplitsFromSurface(const std::vector<VoxelId> &surface, Axis axis) const {
  std::vector<Split> splits;
  std::unordered_map<const MeshRegion *, std::size_t> splitOfRegion;
  for (const VoxelId v : surface) {
    if (!isLinked(v, axis, +1))
      continue;
    MeshRegion *region = dual_.regionOf[v];
    const auto [it, inserted] = splitOfRegion.try_emplace(region, splits.size());
    if (inserted)
      splits.push_back(Split{region, {}, {}, {}, {}});
    splits[it->second].lowSeeds.push_back(v);
    splits[it->second].highSeeds.push_back(mesh_.neighbour(v, axis, +1));
  }
  return splits;
}

void VoxelMeshCutter::floodFillEachSideOfSplits(std::vector<Split> &splits, Axis axis,
                                                const std::string &where) const {
  PerVoxel<char> plusLinkCut(mesh_, 0);
  for (const Split &split : splits)
    for (const VoxelId v : split.lowSeeds)
      plusLinkCut[v] = 1;

  const MeshRegion *region = nullptr;
  Flooder<VoxelMesh> flooder(mesh_);
  flooder.setNeighbourhood(
      [&](const VoxelMesh &mesh, VoxelId id, const std::function<void(VoxelId)> &visit) {
        mesh.forEachNeighbour(id, [&](VoxelId n, const Index3 &offset) {
          const auto [faceAxis, dir] = faceOf(offset);
          const bool isIdVoxelCutByThisCut = faceAxis == axis && plusLinkCut[dir > 0 ? id : n];
          if (isLinked(id, faceAxis, dir) && !isIdVoxelCutByThisCut)
            visit(n);
        });
      });
  flooder.setFilter([&](VoxelId to) { return dual_.regionOf[to] == region; });

  PerVoxel<char> inLowSide(mesh_, 0);
  for (Split &split : splits) {
    region = split.region;
    split.low = flooder.flood(split.lowSeeds);
    for (const VoxelId v : split.low)
      inLowSide[v] = 1;

    split.high = flooder.flood(split.highSeeds);
    for (const VoxelId v : split.high)
      if (inLowSide[v])
        throw CutError(where + ": a dual region of " + std::to_string(region->size()) +
                       " voxels stays connected around the cut");
    if (split.low.size() + split.high.size() != region->size())
      throw std::logic_error(where + ": split sides do not cover their region");
  }
}

void VoxelMeshCutter::createDualCut(const std::vector<Split> &splits, Axis axis) {
  const int cutIndex = cutCount();
  for (const Split &split : splits)
    for (std::size_t i = 0; i < split.lowSeeds.size(); ++i) {
      dual_.cutFaces[split.lowSeeds[i]] |= faceBit(axis, +1);
      dual_.cutFaces[split.highSeeds[i]] |= faceBit(axis, -1);
      addCellFace(dual_.cuts, mesh_.position(split.lowSeeds[i]), axis, +1, cutIndex);
    }
}

std::vector<MeshRegion *> VoxelMeshCutter::replaceSplitRegions(std::vector<Split> &splits) {
  std::vector<MeshRegion *> created;
  for (Split &split : splits) {
    for (std::vector<VoxelId> *side : {&split.low, &split.high}) {
      MeshRegion &child = split.region->addChild(std::move(*side));
      for (const VoxelId v : child.voxels())
        dual_.regionOf[v] = &child;
      created.push_back(&child);
    }
    for (MeshRegion *neighbour : dual_.neighbours[split.region])
      dual_.neighbours[neighbour].erase(split.region);
    dual_.neighbours.erase(split.region);
  }
  return created;
}

void VoxelMeshCutter::updateRegionConnectivity(const std::vector<MeshRegion *> &created) {
  for (MeshRegion *region : created) {
    RegionSet &adjacent = dual_.neighbours[region];
    for (const VoxelId v : region->voxels())
      mesh_.forEachNeighbour(v, [&](VoxelId n) {
        MeshRegion *other = dual_.regionOf[n];
        if (other != region) {
          adjacent.insert(other);
          dual_.neighbours[other].insert(region);
        }
      });
  }
}

void VoxelMeshCutter::markVisible(const std::vector<VoxelId> &surface, Axis axis) {
  const auto visibleBit = static_cast<std::uint8_t>(1u << axisIndex(axis));
  auto isMarked = [&](VoxelId v) { return dual_.visibility[v] & visibleBit; };
  for (const VoxelId v : surface) {
    dual_.visibility[v] |= visibleBit;
    for (const int dir : {-1, +1})
      for (VoxelId n = mesh_.neighbour(v, axis, dir); n != EMPTY_VOXEL && !isMarked(n);
           n = mesh_.neighbour(n, axis, dir))
        dual_.visibility[n] |= visibleBit;
  }
}

void VoxelMeshCutter::rebuildPrimaryRegions() {
  primary_ = noPrimaryRegions();
  try {
    computePrimaryRegions();
  } catch (const PrimaryRegionError &e) {
    primaryRegionError_ = e.what();
  }
}

// =============================================================================
// Valid cuts
// =============================================================================

std::string VoxelMeshCutter::dualStructureError() const {
  if (!primaryRegionError_.empty())
    return "primary regions failed: " + primaryRegionError_;
  if (primary_.regions.empty())
    return "no primary region (no box of 8 dual regions)";
  return {};
}

VoxelMeshCutter::Snapshot VoxelMeshCutter::takeSnapshot() {
  Snapshot snapshot{dualRegions(), dual_, std::move(primary_), primaryRegionError_};
  primary_ = noPrimaryRegions();
  return snapshot;
}

void VoxelMeshCutter::restore(Snapshot &snapshot) {
  for (MeshRegion *leaf : snapshot.leaves)
    leaf->clearChildren();
  dual_ = std::move(snapshot.dual);
  primary_ = std::move(snapshot.primary);
  primaryRegionError_ = std::move(snapshot.primaryError);
}

/// Axis along which `dual` has neither a child nor a parent, or -1.
int VoxelMeshCutter::loneAxis(const MeshRegion &dual) const {
  unsigned adjacent = 0;
  for (const VoxelId v : dual.voxels())
    for (int axis = 0; axis < 3; ++axis)
      for (const int dir : {-1, +1}) {
        const VoxelId n = mesh_.neighbour(v, axisFromIndex(axis), dir);
        if (n != EMPTY_VOXEL && dual_.regionOf[n] != &dual)
          adjacent |= 1u << axis;
      }
  for (int axis = 0; axis < 3; ++axis)
    if (!(adjacent & (1u << axis)))
      return axis;
  return -1;
}

/// Seed of a cut normal to `axis` through the middle of `dual`: of its
/// voxels just below the middle plane and linked to a +axis voxel of
/// `dual`, the closest to the middle of its bounding box. EMPTY_VOXEL if none.
VoxelId VoxelMeshCutter::middleSeed(const MeshRegion &dual, int axis) const {
  const auto [lo, hi] = mesh_.bounds(dual.voxels());
  const VoxelMesh::Index plane = (lo[axis] + hi[axis]) / 2;
  const Eigen::Vector3d middle = 0.5 * (lo + hi).cast<double>().matrix();
  VoxelId best = EMPTY_VOXEL;
  double bestDistance = std::numeric_limits<double>::infinity();
  for (const VoxelId v : dual.voxels()) {
    const Index3 &cell = mesh_.position(v);
    if (cell[axis] != plane - 1 || !isLinked(v, axisFromIndex(axis), +1) ||
        dual_.regionOf[mesh_.neighbour(v, axisFromIndex(axis), +1)] != &dual)
      continue;
    const double distance =
        (cell.cast<double>().matrix() + Eigen::Vector3d::Constant(0.5) - middle).squaredNorm();
    if (distance < bestDistance) {
      bestDistance = distance;
      best = v;
    }
  }
  return best;
}

void VoxelMeshCutter::splitLoneRegions() {
  for (bool split = true; split;) {
    split = false;
    for (const MeshRegion *dual : dualRegions()) {
      const int axis = loneAxis(*dual);
      if (axis < 0)
        continue;
      const VoxelId seed = middleSeed(*dual, axis);
      if (seed == EMPTY_VOXEL)
        throw CutError(std::string("a dual region with no neighbour along ") +
                       axisName(axisFromIndex(axis)) + " is too thin to split in the middle");
      cut(seed, axisFromIndex(axis));
      split = true;
      break;
    }
  }
}

void VoxelMeshCutter::cutAndCheck(const std::vector<PlannedCut> &cuts) {
  for (const PlannedCut &planned : cuts)
    cut(planned.seed, planned.axis);
  splitLoneRegions();
  const std::string why = dualStructureError();
  if (!why.empty())
    throw NoPrimaryRegionError(toUpper("no primary region can be built after the cut(s): " + why));
}

void VoxelMeshCutter::cutValid(const std::vector<PlannedCut> &cuts) {
  Snapshot snapshot = takeSnapshot();
  try {
    cutAndCheck(cuts);
  } catch (...) {
    restore(snapshot);
    throw;
  }
}

void VoxelMeshCutter::tryCuts(const std::vector<PlannedCut> &cuts,
                              const std::function<void()> &inspect) {
  Snapshot snapshot = takeSnapshot();
  try {
    cutAndCheck(cuts);
    inspect();
  } catch (...) {
    restore(snapshot);
    throw;
  }
  restore(snapshot);
}
