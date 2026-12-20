// Primary regions of VoxelMeshCutter: boxes of 8 dual regions, their voxels,
// nodes, edges and skin sides (doc/algorithm.typ, "Primary regions").

#include "VoxelMeshCutter.hpp"

#include "Flooder.hpp"
#include "QuadMeshAdjacency.hpp"
#include "ShortestPath.hpp"

#include <algorithm>
#include <iterator>
#include <limits>
#include <map>
#include <queue>

namespace {

using Index = VoxelMesh::Index;
using Index3 = VoxelMesh::Index3;
using DualInfo = VoxelMeshCutter::DualInfo;
using PrimaryEdge = VoxelMeshCutter::PrimaryEdge;
using PrimaryRegion = VoxelMeshCutter::PrimaryRegion;
using DualIndexMap = std::unordered_map<const MeshRegion *, int>;
using DualIndex = int;
using BoxIndex = int;

/// Dual region index at each corner of a box.
using Box = std::array<DualIndex, 8>;
/// Per corner position of a dual region: the box claiming it, or noBox.
using CornerClaims = std::array<BoxIndex, 8>;
/// [axis][dual]: sorted indices of the dual's children along the axis.
using DualChildLists = std::array<std::vector<std::vector<DualIndex>>, 3>;
/// [axis][side]: whether some box claims the dual region on that side.
using ClaimedSides = std::array<std::array<bool, 2>, 3>;

constexpr int noBox = -1;

std::vector<DualIndex> intersect(const std::vector<DualIndex> &a, const std::vector<DualIndex> &b) {
  std::vector<DualIndex> common;
  std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(common));
  return common;
}

std::string cornerString(const Index3 &corner) {
  return "(" + std::to_string(corner[0]) + ", " + std::to_string(corner[1]) + ", " +
         std::to_string(corner[2]) + ")";
}

DualIndexMap dualIndexMap(const std::vector<MeshRegion *> &duals) {
  DualIndexMap index;
  for (std::size_t d = 0; d < duals.size(); ++d)
    index[duals[d]] = static_cast<int>(d);
  return index;
}

// --- Boxes -------------------------------------------------------------------

DualChildLists childLists(const std::vector<DualInfo> &infos, const DualIndexMap &index) {
  DualChildLists children;
  for (int axis = 0; axis < 3; ++axis)
    for (const DualInfo &info : infos) {
      std::vector<DualIndex> list;
      for (MeshRegion *child : info.children[axis])
        list.push_back(index.at(child));
      std::sort(list.begin(), list.end());
      list.erase(std::unique(list.begin(), list.end()), list.end());
      children[axis].push_back(std::move(list));
    }
  return children;
}

bool hasDistinctCorners(Box box) {
  std::sort(box.begin(), box.end());
  return std::adjacent_find(box.begin(), box.end()) == box.end();
}

/// Dual region R with children A (X), B (Y), C (Z) closing up into AB, AC, BC
/// and ABC. Corner c = dx + 2 dy + 4 dz.
std::vector<Box> findBoxes(const DualChildLists &children) {
  auto childrenOf = [&](int dual, int axis) -> const std::vector<DualIndex> & {
    return children[axis][dual];
  };
  const int dualCount = static_cast<int>(children[0].size());

  std::vector<Box> boxes;
  for (DualIndex r = 0; r < dualCount; ++r)
    for (const DualIndex A : childrenOf(r, 0))
      for (const DualIndex B : childrenOf(r, 1))
        for (const DualIndex C : childrenOf(r, 2))
          for (const DualIndex AB : intersect(childrenOf(A, 1), childrenOf(B, 0)))
            for (const DualIndex AC : intersect(childrenOf(A, 2), childrenOf(C, 0)))
              for (const DualIndex BC : intersect(childrenOf(B, 2), childrenOf(C, 1)))
                for (const DualIndex ABC : intersect(
                         intersect(childrenOf(AB, 2), childrenOf(AC, 1)), childrenOf(BC, 0))) {
                  const Box box{r, A, B, AB, C, AC, BC, ABC};
                  if (hasDistinctCorners(box))
                    boxes.push_back(box);
                }
  return boxes;
}

std::vector<CornerClaims> claimCorners(const std::vector<Box> &boxes, std::size_t dualCount) {
  CornerClaims unclaimed;
  unclaimed.fill(noBox);
  std::vector<CornerClaims> claims(dualCount, unclaimed);
  for (int b = 0; b < static_cast<int>(boxes.size()); ++b)
    for (int corner = 0; corner < 8; ++corner) {
      const int dual = boxes[b][corner];
      DualIndex &claim = claims[dual][corner];
      if (claim != noBox)
        throw PrimaryRegionError("dual region " + std::to_string(dual) + " is corner " +
                                 std::to_string(corner) + " of two boxes (" +
                                 std::to_string(claim) + " and " + std::to_string(b) + ")");
      claim = b;
    }
  return claims;
}

// --- Voxels of the boxes -------------------------------------------------------

ClaimedSides claimedSides(const CornerClaims &claims) {
  ClaimedSides sides{};
  for (int corner = 0; corner < 8; ++corner)
    if (claims[corner] != noBox)
      for (int axis = 0; axis < 3; ++axis)
        sides[axis][(corner >> axis) & 1] = true;
  return sides;
}

/// Which corner of its box a cell of a dual region is. On an axis where the
/// region is claimed on both sides, it is split through its node: cells below
/// the node's plane go to the boxes on its parent side.
int boxCornerOfCell(const Index3 &cell, const Index3 &node, const ClaimedSides &sides) {
  int corner = 0;
  for (int axis = 0; axis < 3; ++axis) {
    const bool splitThroughNode = sides[axis][0] && sides[axis][1];
    const bool plusSideCorner = splitThroughNode ? cell[axis] < node[axis] : sides[axis][1];
    corner |= static_cast<int>(plusSideCorner) << axis;
  }
  return corner;
}

void assignClaimedVoxels(const VoxelMesh &mesh, const std::vector<MeshRegion *> &duals,
                         const std::vector<DualInfo> &infos,
                         const std::vector<CornerClaims> &claims, PerVoxel<std::int32_t> &primaryOf,
                         std::vector<std::vector<VoxelId>> &boxVoxels) {
  for (std::size_t d = 0; d < duals.size(); ++d) {
    const ClaimedSides sides = claimedSides(claims[d]);
    for (const VoxelId v : duals[d]->voxels()) {
      const int box = claims[d][boxCornerOfCell(mesh.position(v), infos[d].node, sides)];
      if (box == noBox)
        continue;
      primaryOf[v] = box;
      boxVoxels[box].push_back(v);
    }
  }
}

/// Breadth first from every claimed voxel at once: first within each dual
/// region, then across dual regions.
void floodUnclaimedVoxels(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                          PerVoxel<std::int32_t> &primaryOf,
                          std::vector<std::vector<VoxelId>> &boxVoxels) {
  for (const bool sameDualOnly : {true, false}) {
    std::queue<VoxelId> pending;
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
      if (primaryOf[v] != noBox)
        pending.push(v);
    while (!pending.empty()) {
      const VoxelId v = pending.front();
      pending.pop();
      mesh.forEachNeighbour(v, [&](VoxelId n) {
        if (primaryOf[n] != noBox || (sameDualOnly && dualOf[n] != dualOf[v]))
          return;
        primaryOf[n] = primaryOf[v];
        boxVoxels[primaryOf[v]].push_back(n);
        pending.push(n);
      });
    }
  }
}

void checkNodesInBoxes(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                       const std::vector<DualInfo> &infos,
                       const PerVoxel<std::int32_t> &primaryOf) {
  for (int b = 0; b < static_cast<int>(boxes.size()); ++b)
    for (const int dual : boxes[b]) {
      const Index3 &node = infos[dual].node;
      bool inBox = false;
      mesh.forEachVoxelAroundCorner(node, [&](VoxelId v, int) { inBox |= primaryOf[v] == b; });
      if (!inBox)
        throw PrimaryRegionError("node " + cornerString(node) + " of dual region " +
                                 std::to_string(dual) + " is not in primary region " +
                                 std::to_string(b) + ", which contains it");
    }
}

std::vector<PrimaryRegion> makePrimaryRegions(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                                              const std::vector<MeshRegion *> &duals,
                                              std::vector<std::vector<VoxelId>> &boxVoxels) {
  std::vector<PrimaryRegion> primaries(boxes.size());
  for (std::size_t b = 0; b < boxes.size(); ++b) {
    primaries[b].region = std::make_unique<MeshRegion>(mesh, std::move(boxVoxels[b]));
    for (int corner = 0; corner < 8; ++corner)
      primaries[b].duals[corner] = duals[boxes[b][corner]];
  }
  return primaries;
}

// --- Edges -----------------------------------------------------------------------

/// One edge per pair of neighbouring box corners, shared between boxes.
std::vector<PrimaryEdge> makeEdges(const std::vector<Box> &boxes,
                                   const std::vector<MeshRegion *> &duals,
                                   std::vector<PrimaryRegion> &primaries) {
  std::vector<PrimaryEdge> edges;
  std::map<std::pair<int, int>, int> edgeOfDuals;
  for (std::size_t b = 0; b < boxes.size(); ++b)
    for (int k = 0; k < 12; ++k) {
      const int axis = VoxelMeshCutter::boxEdgeAxis(k);
      const int lowDual = boxes[b][VoxelMeshCutter::boxEdgeCorner(k)];
      const int highDual = boxes[b][VoxelMeshCutter::boxEdgeCorner(k) | (1 << axis)];
      const auto [it, inserted] =
          edgeOfDuals.try_emplace({lowDual, highDual}, static_cast<int>(edges.size()));
      if (inserted) {
        PrimaryEdge edge;
        edge.duals = {duals[lowDual], duals[highDual]};
        edge.axis = axisFromIndex(axis);
        edges.push_back(std::move(edge));
      }
      edges[it->second].primaries.push_back(static_cast<int>(b));
      primaries[b].edges[k] = it->second;
    }
  return edges;
}

/// Whether the dual region has a parent and a child on every axis: its node
/// is then inside the mesh, the only one allowed off the open surface.
bool isInnerDual(const DualInfo &info) {
  for (int axis = 0; axis < 3; ++axis)
    if (info.parents[axis].empty() || info.children[axis].empty())
      return false;
  return true;
}

/// Whether grid corner `corner` is on the mesh's open surface: one of the 8
/// cells around it is empty or outside the grid.
bool onOpenSurface(const VoxelMesh &mesh, const Index3 &corner) {
  int voxelsAround = 0;
  mesh.forEachVoxelAroundCorner(corner, [&](VoxelId, int) { ++voxelsAround; });
  return voxelsAround < 8;
}

/// Whether the grid edge (corner, corner + axis) lies where all the `sharing`
/// primary regions meet: each owns some, but not all, of the 4 cells around it.
bool onBoundaryBetween(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                       const Index3 &corner, Axis axis, const std::vector<int> &sharing) {
  std::array<int, 4> primaryAround;
  const auto cells = VoxelMesh::cellsAroundEdge(corner, axis);
  for (int n = 0; n < 4; ++n) {
    const VoxelId v = mesh.voxelAt(cells[n]);
    primaryAround[n] = v == EMPTY_VOXEL ? noBox : primaryOf[v];
  }
  for (const int primary : sharing) {
    const auto owned = std::count(primaryAround.begin(), primaryAround.end(), primary);
    if (owned == 0 || owned == 4)
      return false;
  }
  return true;
}

/// Per axis, the side of the mesh the dual region is on: -1 with only
/// children (the -axis side), +1 with only parents, 0 with both (inside along
/// that axis). A box corner always has a parent or a child on every axis.
int dualNormal(const DualInfo &info, int axis) {
  return static_cast<int>(!info.parents[axis].empty()) -
         static_cast<int>(!info.children[axis].empty());
}

/// Whether the path of an edge along `axis` may go through the inside of the
/// mesh: both its dual regions have a 0 normal on the two other axes.
/// Otherwise it must stay on the open surface.
bool mayCrossInside(Axis axis, const DualInfo &low, const DualInfo &high) {
  for (int other = 0; other < 3; ++other)
    if (other != axisIndex(axis) && (dualNormal(low, other) != 0 || dualNormal(high, other) != 0))
      return false;
  return true;
}

/// The pieces of the open surface through a grid corner. Of the 8 cells
/// around it (cells outside the grid are empty), filled ones are grouped by
/// shared faces, and so are empty ones; each filled group touching an empty
/// group across a face is a sheet. A flat or bent surface has one sheet. A
/// corner whose cells are all filled but two diagonally opposite ones (or the
/// other way round) has two, touching only at the corner.
class CornerSheets {
public:
  static constexpr int maxSheets = 12; // at most one per face between the 8 cells

  CornerSheets(const VoxelMesh &mesh, const Index3 &corner) {
    // Cell k: bit a set when on the +a side of the corner.
    std::array<bool, 8> filled;
    std::array<int, 8> group;
    for (int k = 0; k < 8; ++k) {
      filled[k] = mesh.voxelAt(corner + VoxelMesh::cubeCornerOffset(k) - Index3::Ones()) !=
                  EMPTY_VOXEL;
      group[k] = k;
    }
    for (bool changed = true; changed;) {
      changed = false;
      for (int k = 0; k < 8; ++k)
        for (int a = 0; a < 3; ++a) {
          const int n = k ^ (1 << a);
          if (filled[n] == filled[k] && group[n] < group[k]) {
            group[k] = group[n];
            changed = true;
          }
        }
    }

    std::vector<std::pair<int, int>> sheets; // (filled group, empty group)
    for (int axis = 0; axis < 3; ++axis)
      for (const bool high : {false, true})
        for (int face = 0; face < 4; ++face) {
          const int across = (axis + 1 + face / 2) % 3, other = 3 - axis - across;
          const int k = (static_cast<int>(high) << axis) | ((face % 2) << other);
          const int n = k | (1 << across);
          int &sheet = faceSheets_[edge(axis, high)][face];
          sheet = -1;
          if (filled[k] == filled[n])
            continue;
          const std::pair<int, int> key =
              filled[k] ? std::make_pair(group[k], group[n]) : std::make_pair(group[n], group[k]);
          const auto it = std::find(sheets.begin(), sheets.end(), key);
          sheet = static_cast<int>(it - sheets.begin());
          if (it == sheets.end())
            sheets.push_back(key);
        }
  }

  /// Sheet of face `face` (0 to 3) around the grid edge leaving the corner
  /// towards +axis (high) or -axis, or -1 if the face is not on the surface.
  /// Face f lies between two of the edge's 4 cells, across axis
  /// (axis + 1 + f / 2) % 3, on side f % 2 of the remaining axis: both
  /// corners of a grid edge number its faces the same way.
  int faceSheet(int axis, bool high, int face) const { return faceSheets_[edge(axis, high)][face]; }

private:
  static int edge(int axis, bool high) { return 2 * axis + static_cast<int>(high); }

  std::array<std::array<int, 4>, 6> faceSheets_{};
};

/// The grid corners on the open surface, one state per sheet, so that a path
/// along it never crosses from one sheet to another where they only touch at
/// a corner or along an edge. Both ends of the path are on any sheet.
struct SurfaceSheetGraph {
  static constexpr Index stride = CornerSheets::maxSheets + 1;
  static constexpr int anySheet = CornerSheets::maxSheets;

  const VoxelMesh &mesh;
  Index goal; ///< VoxelMesh::cornerIndex of the path's end

  static Index state(Index corner, int sheet) { return corner * stride + sheet; }
  static Index cornerOf(Index state) { return state / stride; }
};

} // namespace

template <>
struct MeshTraits<SurfaceSheetGraph> {
  using Id = Index;
  static constexpr Id invalid = -1;

  static std::size_t elementCount(const SurfaceSheetGraph &g) {
    return static_cast<std::size_t>(g.mesh.cornerCount() * SurfaceSheetGraph::stride);
  }
  static std::size_t index(Id id) { return static_cast<std::size_t>(id); }

  /// Along every grid edge with a face on the state's sheet, to the sheet of
  /// that face at the other corner.
  template <typename F>
  static void forEachNeighbour(const SurfaceSheetGraph &g, Id id, F &&f) {
    const int sheet = static_cast<int>(id % SurfaceSheetGraph::stride);
    const Index3 corner = g.mesh.cornerFromIndex(SurfaceSheetGraph::cornerOf(id));
    const CornerSheets here(g.mesh, corner);
    for (int axis = 0; axis < 3; ++axis)
      for (const bool high : {false, true}) {
        Index3 next = corner;
        next[axis] += high ? 1 : -1;
        if (!g.mesh.containsCorner(next))
          continue;
        const Index nextCorner = g.mesh.cornerIndex(next);
        const CornerSheets there(g.mesh, next);
        for (int face = 0; face < 4; ++face) {
          const int from = here.faceSheet(axis, high, face);
          if (from == -1 || (sheet != SurfaceSheetGraph::anySheet && from != sheet))
            continue;
          f(SurfaceSheetGraph::state(nextCorner, nextCorner == g.goal
                                                     ? SurfaceSheetGraph::anySheet
                                                     : there.faceSheet(axis, !high, face)));
        }
      }
  }
};

namespace {

void traceEdgePaths(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                    const std::vector<DualInfo> &infos, const DualIndexMap &index,
                    double sharpEdgeBonus, std::vector<PrimaryEdge> &edges) {
  auto gridEdgeCost = [&](Index from, Index to, const std::vector<int> &sharing) {
    const Index3 a = mesh.cornerFromIndex(from), b = mesh.cornerFromIndex(to);
    int axis = 0;
    while (a[axis] == b[axis])
      ++axis;
    const Index3 low = a.min(b);
    if (!onBoundaryBetween(mesh, primaryOf, low, axisFromIndex(axis), sharing))
      return -1.0;
    return mesh.isSharpEdge(low, axisFromIndex(axis)) ? 1.0 - sharpEdgeBonus : 1.0;
  };

  const VoxelCornerGraph cornerGraph{mesh};
  for (PrimaryEdge &edge : edges) {
    const int lowDual = index.at(edge.duals[0]), highDual = index.at(edge.duals[1]);
    const Index from = mesh.cornerIndex(infos[lowDual].node);
    const Index to = mesh.cornerIndex(infos[highDual].node);
    const std::string what = "edge between the nodes of dual regions " + std::to_string(lowDual) +
                             " and " + std::to_string(highDual);
    if (from == to)
      throw PrimaryRegionError(what + ": both nodes are the same grid corner");

    // The path lies where all the boxes sharing the edge meet, and on the
    // open surface unless both nodes are inside on the two other axes.
    const bool inside = mayCrossInside(edge.axis, infos[lowDual], infos[highDual]);
    if (inside) {
      edge.path = shortestPath(cornerGraph, from, to, [&](Index i, Index j) {
        return gridEdgeCost(i, j, edge.primaries);
      });
    } else {
      const SurfaceSheetGraph surface{mesh, to};
      const std::vector<Index> states = shortestPath(
          surface, SurfaceSheetGraph::state(from, SurfaceSheetGraph::anySheet),
          SurfaceSheetGraph::state(to, SurfaceSheetGraph::anySheet), [&](Index i, Index j) {
            return gridEdgeCost(SurfaceSheetGraph::cornerOf(i), SurfaceSheetGraph::cornerOf(j),
                                edge.primaries);
          });
      edge.path.clear();
      for (const Index state : states)
        edge.path.push_back(SurfaceSheetGraph::cornerOf(state));
    }
    if (edge.path.empty())
      throw PrimaryRegionError(what + ": no path along the boundary between their " +
                               std::to_string(edge.primaries.size()) + " primary region(s)" +
                               (inside ? "" : " on the mesh's open surface"));
  }
}

// --- Skin sides ---------------------------------------------------------------------

class GridEdgeKeys {
public:
  explicit GridEdgeKeys(const VoxelMesh &mesh)
      : cornerCount_(static_cast<std::uint64_t>(mesh.cornerCount())) {}

  std::uint64_t operator()(Index a, Index b) const {
    if (a > b)
      std::swap(a, b);
    return static_cast<std::uint64_t>(a) * cornerCount_ + static_cast<std::uint64_t>(b);
  }

private:
  std::uint64_t cornerCount_;
};

/// Grid edges of the 12 paths of `primary` -> box edge k.
std::unordered_map<std::uint64_t, int> boxEdgeOfGridEdges(const PrimaryRegion &primary,
                                                          const std::vector<PrimaryEdge> &edges,
                                                          const GridEdgeKeys &key) {
  std::unordered_map<std::uint64_t, int> boxEdge;
  for (int k = 0; k < 12; ++k) {
    const auto &path = edges[primary.edges[k]].path;
    for (std::size_t i = 0; i + 1 < path.size(); ++i)
      boxEdge.emplace(key(path[i], path[i + 1]), k);
  }
  return boxEdge;
}

/// The box side whose 4 edges best match the edges bordering a patch; ties go
/// to the side most of the patch's quads face.
int bestMatchingSide(const std::array<bool, 12> &bordering, const std::array<int, 6> &facingVotes) {
  int best = 0, bestScore = -1, bestVotes = -1;
  for (int side = 0; side < 6; ++side) {
    const int axis = side / 2, high = side % 2;
    int score = 0;
    for (int k = 0; k < 12; ++k)
      if (bordering[k] && VoxelMeshCutter::boxEdgeAxis(k) != axis &&
          ((VoxelMeshCutter::boxEdgeCorner(k) >> axis) & 1) == high)
        ++score;
    if (score > bestScore || (score == bestScore && facingVotes[side] > bestVotes)) {
      best = side;
      bestScore = score;
      bestVotes = facingVotes[side];
    }
  }
  return best;
}

/// Splits the skin of `primary` into patches along its edge paths, and gives
/// each patch a box side.
void labelSkinSides(const VoxelMesh &mesh, const std::vector<PrimaryEdge> &edges,
                    PrimaryRegion &primary) {
  using QuadId = QuadMesh::CellId;
  using PointId = QuadMesh::PointId;

  const MeshRegionBoundaries &skin = primary.region->boundaries();
  const GridEdgeKeys key(mesh);
  const auto boxEdge = boxEdgeOfGridEdges(primary, edges, key);
  auto boxEdgeAlong = [&](PointId p, PointId q) {
    const auto it = boxEdge.find(key(skin.pointCorner(p), skin.pointCorner(q)));
    return it == boxEdge.end() ? -1 : it->second;
  };

  const QuadMeshAdjacency adjacency(skin);
  Flooder<QuadMeshAdjacency> patchFlooder(adjacency);
  patchFlooder.setNeighbourhood(
      [&](const QuadMeshAdjacency &adj, QuadId q, const std::function<void(QuadId)> &visit) {
        adj.forEachNeighbour(q, [&](QuadId n, PointId p, PointId r) {
          if (boxEdgeAlong(p, r) == -1)
            visit(n);
        });
      });

  primary.skinFaces.assign(skin.cellCount(), VoxelMeshCutter::XMinus);
  std::vector<char> labelled(skin.cellCount(), 0);
  for (QuadId start = 0; start < static_cast<QuadId>(skin.cellCount()); ++start) {
    if (labelled[start])
      continue;
    const std::vector<QuadId> patch = patchFlooder.flood(start);

    std::array<bool, 12> bordering{};
    std::array<int, 6> facingVotes{};
    for (const QuadId q : patch) {
      for (int e = 0; e < 4; ++e) {
        const auto [p, r] = adjacency.edge(q, e);
        const int k = boxEdgeAlong(p, r);
        if (k != -1)
          bordering[k] = true;
      }
      ++facingVotes[dominantSide(quadNormal(skin, q))];
    }

    const auto side = static_cast<VoxelMeshCutter::Face>(bestMatchingSide(bordering, facingVotes));
    for (const QuadId q : patch) {
      primary.skinFaces[q] = side;
      labelled[q] = 1;
    }
  }
}

// --- Dual info -------------------------------------------------------------------

void collectBoundsAndNeighbours(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                                const MeshRegion &dual, DualInfo &info) {
  std::tie(info.lo, info.hi) = mesh.bounds(dual.voxels());
  info.middle = (info.lo + info.hi) / 2;
  for (const VoxelId v : dual.voxels())
    for (int axis = 0; axis < 3; ++axis)
      for (const int dir : {-1, +1}) {
        const VoxelId n = mesh.neighbour(v, axisFromIndex(axis), dir);
        if (n != EMPTY_VOXEL && dualOf[n] != &dual)
          (dir > 0 ? info.children : info.parents)[axis].insert(dualOf[n]);
      }
}

/// On each axis: the middle with both a parent and a child (or neither),
/// otherwise the side away from the one it has.
Index3 nodeTarget(const DualInfo &info) {
  Index3 target;
  for (int axis = 0; axis < 3; ++axis) {
    const bool hasChild = !info.children[axis].empty();
    const bool hasParent = !info.parents[axis].empty();
    target[axis] = hasChild == hasParent ? info.middle[axis]
                   : hasChild            ? info.lo[axis]
                                         : info.hi[axis];
  }
  return target;
}

/// Axes where the region has both a parent and a child, so may be split
/// through its node: bit a for axis a.
unsigned splitAxes(const DualInfo &info) {
  unsigned axes = 0;
  for (int axis = 0; axis < 3; ++axis)
    if (!info.children[axis].empty() && !info.parents[axis].empty())
      axes |= 1u << axis;
  return axes;
}

/// Whether `corner` touches the region in every combination of sides of the
/// split axes, so that it is in every piece of the split.
bool touchesEveryPiece(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                       const MeshRegion &dual, const Index3 &corner, unsigned splitAxes) {
  std::uint8_t touchedPieces = 0; // bit s: a cell on sides s (bit a: above the corner along a)
  mesh.forEachVoxelAroundCorner(corner, [&](VoxelId v, int cornerOfCell) {
    if (dualOf[v] == &dual)
      touchedPieces |= static_cast<std::uint8_t>(
          1u << ((~static_cast<unsigned>(cornerOfCell) & 7u) & splitAxes));
  });
  for (unsigned sides = 0; sides < 8; ++sides)
    if ((sides & ~splitAxes) == 0 && !(touchedPieces & (1u << sides)))
      return false;
  return true;
}

/// Whether `corner` lies on the middle plane of the bounding box on every split axis.
bool onMiddlePlanes(const Index3 &corner, const DualInfo &info, unsigned splitAxes) {
  for (int axis = 0; axis < 3; ++axis)
    if ((splitAxes & (1u << axis)) && corner[axis] != info.middle[axis])
      return false;
  return true;
}

/// The corner of the region's voxels closest to the target, by preference:
/// on the middle planes of the split axes and touching every piece (so the
/// region is split through the middle of its bounding box), else touching
/// every piece, else any. Unless the region is inner (isInnerDual), corners
/// on the open surface come first for the first two; if there is none, the
/// same two off the surface.
Index3 closestNode(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                   const MeshRegion &dual, const DualInfo &info) {
  const unsigned axes = splitAxes(info);
  const bool preferOpen = !isInnerDual(info);
  enum Preference {
    OpenOnMiddlePlanes = 0,
    OpenTouchesEveryPiece = 1,
    OnMiddlePlanes = 2,
    TouchesEveryPiece = 3,
    AnyCorner = 4,
  };
  std::array<Index, 5> bestDistance;
  bestDistance.fill(std::numeric_limits<Index>::max());
  std::array<Index3, 5> best;
  best.fill(info.target);

  for (const VoxelId v : dual.voxels())
    for (int c = 0; c < 8; ++c) {
      const Index3 corner = mesh.position(v) + VoxelMesh::cubeCornerOffset(c);
      const Index distance = (corner - info.target).square().sum();
      auto consider = [&](Preference preference) {
        if (distance < bestDistance[preference]) {
          bestDistance[preference] = distance;
          best[preference] = corner;
        }
      };
      consider(AnyCorner);
      if (!touchesEveryPiece(mesh, dualOf, dual, corner, axes))
        continue;
      const bool middle = onMiddlePlanes(corner, info, axes);
      consider(TouchesEveryPiece);
      if (middle)
        consider(OnMiddlePlanes);
      if (preferOpen && !onOpenSurface(mesh, corner))
        continue;
      consider(OpenTouchesEveryPiece);
      if (middle)
        consider(OpenOnMiddlePlanes);
    }
  for (const Preference preference :
       {OpenOnMiddlePlanes, OpenTouchesEveryPiece, OnMiddlePlanes, TouchesEveryPiece})
    if (bestDistance[preference] != std::numeric_limits<Index>::max())
      return best[preference];
  return best[AnyCorner];
}

// --- Coordinates -------------------------------------------------------------------

using BoxSide = std::array<const MeshRegion *, 4>;

BoxSide boxSide(const PrimaryRegion &primary, int axis, bool high) {
  BoxSide side{};
  int n = 0;
  for (int corner = 0; corner < 8; ++corner)
    if (((corner >> axis) & 1) == static_cast<int>(high))
      side[n++] = primary.duals[corner];
  return side;
}

/// Places the regions of `group` at coordinates found breadth first from
/// group[0], adding the regions it reaches to `group`.
void layOutGroup(const std::vector<PrimaryRegion> &primaries,
                 const std::array<std::map<BoxSide, std::size_t>, 3> &regionOfLowSide,
                 const std::array<std::map<BoxSide, std::size_t>, 3> &regionOfHighSide,
                 std::vector<std::size_t> &group, std::vector<char> &placed,
                 std::vector<Index3> &coords) {
  for (std::size_t i = 0; i < group.size(); ++i) {
    const std::size_t p = group[i];
    for (int axis = 0; axis < 3; ++axis)
      for (const int dir : {+1, -1}) {
        // The +axis neighbour's low side is p's high side, and the other way round.
        const auto &regionOfSide = dir > 0 ? regionOfLowSide[axis] : regionOfHighSide[axis];
        const auto it = regionOfSide.find(boxSide(primaries[p], axis, dir > 0));
        if (it == regionOfSide.end() || placed[it->second])
          continue;
        placed[it->second] = 1;
        coords[it->second] = coords[p];
        coords[it->second][axis] += dir;
        group.push_back(it->second);
      }
  }
}

/// Moves `group` along X so that it starts at `startX`; returns where the next group starts.
Index shiftGroupAlongX(const std::vector<std::size_t> &group, Index startX,
                       std::vector<Index3> &coords) {
  Index minX = coords[group[0]][0], maxX = minX;
  for (const std::size_t p : group) {
    minX = std::min(minX, coords[p][0]);
    maxX = std::max(maxX, coords[p][0]);
  }
  for (const std::size_t p : group)
    coords[p][0] += startX - minX;
  return startX + maxX - minX + 2;
}

} // namespace

// =============================================================================
// VoxelMeshCutter: primary regions
// =============================================================================

void VoxelMeshCutter::setSharpEdgeBonus(double bonus) {
  if (!(bonus >= 0.0 && bonus < 1.0))
    throw std::invalid_argument("VoxelMeshCutter::setSharpEdgeBonus: bonus must be in [0, 1)");
  sharpEdgeBonus_ = bonus;
}

void VoxelMeshCutter::computePrimaryRegions() {
  const std::vector<MeshRegion *> duals = dualRegions();
  const DualIndexMap index = dualIndexMap(duals);
  std::vector<DualInfo> infos;
  for (const MeshRegion *dual : duals)
    infos.push_back(dualInfo(*dual));

  const std::vector<Box> boxes = findBoxes(childLists(infos, index));
  const std::vector<CornerClaims> claims = claimCorners(boxes, duals.size());

  PrimaryStructure result = noPrimaryRegions();
  std::vector<std::vector<VoxelId>> boxVoxels(boxes.size());
  assignClaimedVoxels(mesh_, duals, infos, claims, result.primaryOf, boxVoxels);
  result.unclaimedVoxels =
      static_cast<std::size_t>(std::count(result.primaryOf.begin(), result.primaryOf.end(), noBox));
  floodUnclaimedVoxels(mesh_, dual_.regionOf, result.primaryOf, boxVoxels);
  checkNodesInBoxes(mesh_, boxes, infos, result.primaryOf);

  result.regions = makePrimaryRegions(mesh_, boxes, duals, boxVoxels);
  result.edges = makeEdges(boxes, duals, result.regions);
  traceEdgePaths(mesh_, result.primaryOf, infos, index, sharpEdgeBonus_, result.edges);
  for (PrimaryRegion &primary : result.regions)
    labelSkinSides(mesh_, result.edges, primary);
  for (std::size_t d = 0; d < duals.size(); ++d)
    result.nodes.emplace(duals[d], infos[d].node);

  primary_ = std::move(result);
  primaryRegionError_.clear();
}

VoxelMeshCutter::DualInfo VoxelMeshCutter::dualInfo(const MeshRegion &dual) const {
  if (dual_.neighbours.find(&dual) == dual_.neighbours.end())
    throw std::invalid_argument("VoxelMeshCutter::dualInfo: not a dual region");

  DualInfo info;
  collectBoundsAndNeighbours(mesh_, dual_.regionOf, dual, info);
  info.target = nodeTarget(info);
  info.node = closestNode(mesh_, dual_.regionOf, dual, info);
  return info;
}

const VoxelMesh::Index3 &VoxelMeshCutter::node(const MeshRegion &dual) const {
  const auto it = primary_.nodes.find(&dual);
  if (it == primary_.nodes.end())
    throw std::invalid_argument(
        "VoxelMeshCutter::node: no node for this region (not a dual region, or "
        "computePrimaryRegions() not called since the last cut)");
  return it->second;
}

VoxelField<std::int32_t> VoxelMeshCutter::primaryRegionField() const {
  VoxelField<std::int32_t> field(mesh_, -1);
  for (VoxelId v = 0; v < mesh_.voxelCount(); ++v)
    field(mesh_.position(v)) = primary_.primaryOf[v];
  return field;
}

std::vector<VoxelMeshCutter::Index3> VoxelMeshCutter::primaryRegionCoordinates() const {
  const std::vector<PrimaryRegion> &primaries = primary_.regions;
  std::array<std::map<BoxSide, std::size_t>, 3> regionOfLowSide, regionOfHighSide;
  for (std::size_t p = 0; p < primaries.size(); ++p)
    for (int axis = 0; axis < 3; ++axis) {
      regionOfLowSide[axis].emplace(boxSide(primaries[p], axis, false), p);
      regionOfHighSide[axis].emplace(boxSide(primaries[p], axis, true), p);
    }

  std::vector<Index3> coords(primaries.size(), Index3::Zero());
  std::vector<char> placed(primaries.size(), 0);
  Index nextGroupX = 0;
  for (std::size_t root = 0; root < primaries.size(); ++root) {
    if (placed[root])
      continue;
    std::vector<std::size_t> group{root};
    placed[root] = 1;
    layOutGroup(primaries, regionOfLowSide, regionOfHighSide, group, placed, coords);
    nextGroupX = shiftGroupAlongX(group, nextGroupX, coords);
  }
  return coords;
}
