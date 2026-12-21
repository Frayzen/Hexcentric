// Primary regions of VoxelMeshCutter: boxes of 8 dual regions, their voxels,
// nodes, edges and skin sides (doc/algorithm.typ, "Primary regions").

#include "VoxelMeshCutter.hpp"

#include "Flooder.hpp"
#include "QuadMeshAdjacency.hpp"
#include "ShortestPath.hpp"

#include <algorithm>
#include <bitset>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <unordered_set>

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

/// Which corner of its box a cell of a dual region is: the 3 planes through
/// the node split the region into 8 pieces, and cells below the node's plane
/// on an axis are at the +axis end of their box.
int boxCornerOfCell(const Index3 &cell, const Index3 &node) {
  int corner = 0;
  for (int axis = 0; axis < 3; ++axis)
    corner |= static_cast<int>(cell[axis] < node[axis]) << axis;
  return corner;
}

void assignClaimedVoxels(const VoxelMesh &mesh, const std::vector<MeshRegion *> &duals,
                         const std::vector<DualInfo> &infos,
                         const std::vector<CornerClaims> &claims, PerVoxel<std::int32_t> &primaryOf) {
  for (std::size_t d = 0; d < duals.size(); ++d)
    for (const VoxelId v : duals[d]->voxels())
      primaryOf[v] = claims[d][boxCornerOfCell(mesh.position(v), infos[d].node)];
}

/// Breadth first from every claimed voxel at once, so that the primary
/// regions grow evenly.
void floodUnclaimedVoxels(const VoxelMesh &mesh, PerVoxel<std::int32_t> &primaryOf) {
  std::queue<VoxelId> pending;
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (primaryOf[v] != noBox)
      pending.push(v);
  while (!pending.empty()) {
    const VoxelId v = pending.front();
    pending.pop();
    mesh.forEachNeighbour(v, [&](VoxelId n) {
      if (primaryOf[n] != noBox)
        return;
      primaryOf[n] = primaryOf[v];
      pending.push(n);
    });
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

// --- Interface smoothing ----------------------------------------------------------

using Vec3d = Eigen::Vector3d;

/// The side shared by two boxes: `low` is below `high` along `axis`. Its 4
/// nodes go round the side: (0, 0), (1, 0), (1, 1), (0, 1) along the two
/// other axes.
struct Interface {
  BoxIndex low = noBox, high = noBox;
  int axis = 0;
  std::array<Index3, 4> nodes;
};

std::vector<Interface> findInterfaces(const std::vector<Box> &boxes,
                                      const std::vector<DualInfo> &infos) {
  std::vector<Interface> interfaces;
  for (int axis = 0; axis < 3; ++axis) {
    const int u = 1 << ((axis + 1) % 3), v = 1 << ((axis + 2) % 3);
    const std::array<int, 4> around{0, u, u | v, v}; // corners on the low side, in order
    std::map<std::array<DualIndex, 4>, BoxIndex> boxOfLowSide;
    for (BoxIndex b = 0; b < static_cast<BoxIndex>(boxes.size()); ++b) {
      std::array<DualIndex, 4> side;
      for (int i = 0; i < 4; ++i)
        side[i] = boxes[b][around[i]];
      boxOfLowSide.emplace(side, b);
    }
    for (BoxIndex b = 0; b < static_cast<BoxIndex>(boxes.size()); ++b) {
      std::array<DualIndex, 4> side;
      for (int i = 0; i < 4; ++i)
        side[i] = boxes[b][around[i] | (1 << axis)];
      const auto it = boxOfLowSide.find(side);
      if (it == boxOfLowSide.end())
        continue;
      Interface interface{b, it->second, axis, {}};
      for (int i = 0; i < 4; ++i)
        interface.nodes[i] = infos[side[i]].node;
      interfaces.push_back(interface);
    }
  }
  return interfaces;
}

using Triangle = std::array<Vec3d, 3>;

double triangleArea(const Triangle &t) { return 0.5 * (t[1] - t[0]).cross(t[2] - t[0]).norm(); }

/// The interface's quad split into 2 triangles along the diagonal giving the
/// smallest total area.
std::array<Triangle, 2> splitQuad(const std::array<Index3, 4> &nodes) {
  std::array<Vec3d, 4> p;
  for (int i = 0; i < 4; ++i)
    p[i] = nodes[i].cast<double>().matrix();
  const std::array<Triangle, 2> alongFirst{Triangle{p[0], p[1], p[2]}, Triangle{p[0], p[2], p[3]}};
  const std::array<Triangle, 2> alongSecond{Triangle{p[1], p[2], p[3]}, Triangle{p[1], p[3], p[0]}};
  auto area = [](const std::array<Triangle, 2> &ts) { return triangleArea(ts[0]) + triangleArea(ts[1]); };
  return area(alongFirst) <= area(alongSecond) ? alongFirst : alongSecond;
}

/// The point of triangle `t` closest to `p` (Ericson, Real-Time Collision
/// Detection, 5.1.5).
Vec3d closestPointOnTriangle(const Vec3d &p, const Triangle &t) {
  const Vec3d &a = t[0], &b = t[1], &c = t[2];
  const Vec3d ab = b - a, ac = c - a, ap = p - a;
  const double d1 = ab.dot(ap), d2 = ac.dot(ap);
  if (d1 <= 0 && d2 <= 0)
    return a;
  const Vec3d bp = p - b;
  const double d3 = ab.dot(bp), d4 = ac.dot(bp);
  if (d3 >= 0 && d4 <= d3)
    return b;
  const double vc = d1 * d4 - d3 * d2;
  if (vc <= 0 && d1 >= 0 && d3 <= 0)
    return a + d1 / (d1 - d3) * ab;
  const Vec3d cp = p - c;
  const double d5 = ab.dot(cp), d6 = ac.dot(cp);
  if (d6 >= 0 && d5 <= d6)
    return c;
  const double vb = d5 * d2 - d1 * d6;
  if (vb <= 0 && d2 >= 0 && d6 <= 0)
    return a + d2 / (d2 - d6) * ac;
  const double va = d3 * d6 - d5 * d4;
  if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0)
    return b + (d4 - d3) / ((d4 - d3) + (d5 - d6)) * (c - b);
  const double denominator = 1.0 / (va + vb + vc);
  return a + ab * (vb * denominator) + ac * (vc * denominator);
}

/// Distance from `p` to the triangulated interface, positive on the `high`
/// box's side (+axis).
double signedDistance(const Vec3d &p, const std::array<Triangle, 2> &triangles, int axis) {
  double best = std::numeric_limits<double>::infinity(), sign = 1.0;
  for (const Triangle &t : triangles) {
    const Vec3d closest = closestPointOnTriangle(p, t);
    const double distance = (p - closest).norm();
    if (distance >= best)
      continue;
    best = distance;
    Vec3d normal = (t[1] - t[0]).cross(t[2] - t[0]);
    if (normal[axis] < 0)
      normal = -normal;
    const double side = normal.squaredNorm() > 0 ? (p - closest).dot(normal) : p[axis] - closest[axis];
    sign = side < 0 ? -1.0 : 1.0;
  }
  return sign * best;
}

/// Moves voxels across one interface so that it follows the triangulated
/// quad of its 4 nodes.
class InterfaceSmoother {
public:
  /// Voxels closer to the surface than this (in voxel lengths) stay.
  static constexpr double minDistance = 1.0;

  InterfaceSmoother(const VoxelMesh &mesh, const Interface &interface,
                    const std::unordered_set<Index> &nodes, PerVoxel<std::int32_t> &primaryOf)
      : mesh_(mesh), interface_(interface), nodes_(nodes), primaryOf_(primaryOf),
        triangles_(splitQuad(interface.nodes)) {}

  void smooth() {
    for (VoxelId v = 0; v < mesh_.voxelCount(); ++v)
      push(v);
    while (!queue_.empty()) {
      const VoxelId v = queue_.top().second;
      queue_.pop();
      if (!isSwappable(v))
        continue; // stale: it changed since it was queued
      primaryOf_[v] = otherSide(v);
      mesh_.forEachNeighbour(v, [&](VoxelId n) { push(n); });
    }
  }

private:
  bool inInterface(VoxelId v) const {
    return v != EMPTY_VOXEL &&
           (primaryOf_[v] == interface_.low || primaryOf_[v] == interface_.high);
  }
  BoxIndex otherSide(VoxelId v) const {
    return primaryOf_[v] == interface_.low ? interface_.high : interface_.low;
  }

  /// A voxel of one side with a face neighbour on the other.
  bool isInterfaceVoxel(VoxelId v) const {
    if (!inInterface(v))
      return false;
    bool touchesOther = false;
    mesh_.forEachNeighbour(v, [&](VoxelId n) { touchesOther |= primaryOf_[n] == otherSide(v); });
    return touchesOther;
  }

  /// How far the voxel's center is on the wrong side of the triangulated
  /// quad: on the high side for a voxel of the low box, and the other way
  /// round. Negative on its own side.
  double wrongSideDistance(VoxelId v) const {
    const Vec3d center = mesh_.position(v).cast<double>().matrix() + Vec3d::Constant(0.5);
    const double distance = signedDistance(center, triangles_, interface_.axis);
    return primaryOf_[v] == interface_.low ? distance : -distance;
  }

  bool touchesANode(VoxelId v) const {
    for (int c = 0; c < 8; ++c)
      if (nodes_.count(mesh_.cornerIndex(mesh_.position(v) + VoxelMesh::cubeCornerOffset(c))))
        return true;
    return false;
  }

  /// An interface voxel more than minDistance on the wrong side, touching no
  /// node.
  bool isSwappable(VoxelId v) const {
    return isInterfaceVoxel(v) && !touchesANode(v) && wrongSideDistance(v) > minDistance;
  }

  void push(VoxelId v) {
    if (isSwappable(v))
      queue_.emplace(wrongSideDistance(v), v);
  }

  const VoxelMesh &mesh_;
  const Interface &interface_;
  const std::unordered_set<Index> &nodes_;
  PerVoxel<std::int32_t> &primaryOf_;
  std::array<Triangle, 2> triangles_;
  std::priority_queue<std::pair<double, VoxelId>> queue_; // farthest first
};

void smoothInterfaces(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                      const std::vector<DualInfo> &infos, PerVoxel<std::int32_t> &primaryOf) {
  std::unordered_set<Index> nodes;
  for (const DualInfo &info : infos)
    nodes.insert(mesh.cornerIndex(info.node));
  for (const Interface &interface : findInterfaces(boxes, infos))
    InterfaceSmoother(mesh, interface, nodes, primaryOf).smooth();
}

std::vector<std::vector<VoxelId>> voxelsOfBoxes(const VoxelMesh &mesh, std::size_t boxCount,
                                                const PerVoxel<std::int32_t> &primaryOf) {
  std::vector<std::vector<VoxelId>> boxVoxels(boxCount);
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (primaryOf[v] != noBox)
      boxVoxels[primaryOf[v]].push_back(v);
  return boxVoxels;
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

/// Whether grid corner `corner` is on the mesh's open surface: one of the 8
/// cells around it is empty or outside the grid.
bool onOpenSurface(const VoxelMesh &mesh, const Index3 &corner) {
  int voxelsAround = 0;
  mesh.forEachVoxelAroundCorner(corner, [&](VoxelId, int) { ++voxelsAround; });
  return voxelsAround < 8;
}

Index3 unitStep(int axis) {
  Index3 step = Index3::Zero();
  step[axis] = 1;
  return step;
}

/// The surface where the primary regions sharing an edge meet, as a soup of
/// grid edges: those where each of them owns some, but not all, of the 4
/// cells around the grid edge. A grid edge is given by its lower corner.
class BoundarySoup {
public:
  static constexpr double changeDirectionsBonus = 0.001;

  BoundarySoup(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
               const std::vector<int> &sharing)
      : mesh_(mesh), primaryOf_(primaryOf), sharing_(sharing) {}

  bool contains(const Index3 &low, int axis) const {
    if (!mesh_.containsCorner(low) || !mesh_.containsCorner(low + unitStep(axis)))
      return false;
    std::array<int, 4> primaryAround;
    const auto cells = VoxelMesh::cellsAroundEdge(low, axisFromIndex(axis));
    for (int n = 0; n < 4; ++n) {
      const VoxelId v = mesh_.voxelAt(cells[n]);
      primaryAround[n] = v == EMPTY_VOXEL ? noBox : primaryOf_[v];
    }
    for (const int primary : sharing_) {
      const auto owned = std::count(primaryAround.begin(), primaryAround.end(), primary);
      if (owned == 0 || owned == 4)
        return false;
    }
    return true;
  }

  /// changeDirections: whether the grid edge touches soup edges along both
  /// other axes.
  bool changesDirections(const Index3 &low, int axis) const {
    unsigned touchedAxes = 0;
    for (const Index3 &end : {low, Index3(low + unitStep(axis))})
      for (int other = 0; other < 3; ++other)
        if (other != axis)
          for (const Index3 &otherEnd : {Index3(end - unitStep(other)), Index3(end + unitStep(other))})
            if (contains(end.min(otherEnd), other))
              touchedAxes |= 1u << other;
    return touchedAxes == (7u & ~(1u << axis));
  }

  /// d = 1 - changeDirections * 0.001, or -1 off the soup.
  double cost(Index from, Index to) const {
    const Index3 a = mesh_.cornerFromIndex(from), b = mesh_.cornerFromIndex(to);
    int axis = 0;
    while (a[axis] == b[axis])
      ++axis;
    const Index3 low = a.min(b);
    if (!contains(low, axis))
      return -1.0;
    return 1.0 - (changesDirections(low, axis) ? changeDirectionsBonus : 0.0);
  }

private:
  const VoxelMesh &mesh_;
  const PerVoxel<std::int32_t> &primaryOf_;
  const std::vector<int> &sharing_;
};

/// Grid corners of the nodes and of the paths of every edge but `skipped`.
std::unordered_set<Index> cornersInUse(const VoxelMesh &mesh, const std::vector<DualInfo> &infos,
                                       const std::vector<PrimaryEdge> &edges,
                                       std::size_t skipped) {
  std::unordered_set<Index> used;
  for (const DualInfo &info : infos)
    used.insert(mesh.cornerIndex(info.node));
  for (std::size_t e = 0; e < edges.size(); ++e)
    if (e != skipped)
      used.insert(edges[e].path.begin(), edges[e].path.end());
  return used;
}

/// Whether a path goes through a node or a grid corner of another path.
bool pathsCross(const VoxelMesh &mesh, const std::vector<DualInfo> &infos,
                const std::vector<PrimaryEdge> &edges) {
  for (std::size_t e = 0; e < edges.size(); ++e) {
    const std::unordered_set<Index> used = cornersInUse(mesh, infos, edges, e);
    const auto &path = edges[e].path;
    for (std::size_t i = 1; i + 1 < path.size(); ++i)
      if (used.count(path[i]))
        return true;
  }
  return false;
}

/// Shortest path along the boundary soup of the edge, crossing the corners
/// in `used` only when there is no other way.
void traceEdgePath(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                   const std::vector<DualInfo> &infos, const DualIndexMap &index,
                   const std::unordered_set<Index> &used, PrimaryEdge &edge) {
  constexpr double crossingCost = 1e6;
  const int lowDual = index.at(edge.duals[0]), highDual = index.at(edge.duals[1]);
  const Index from = mesh.cornerIndex(infos[lowDual].node);
  const Index to = mesh.cornerIndex(infos[highDual].node);
  const std::string what = "edge between the nodes of dual regions " + std::to_string(lowDual) +
                           " and " + std::to_string(highDual);
  if (from == to)
    throw PrimaryRegionError(what + ": both nodes are the same grid corner");

  const BoundarySoup soup(mesh, primaryOf, edge.primaries);
  edge.path = shortestPath(VoxelCornerGraph{mesh}, from, to, [&](Index i, Index j) {
    const double cost = soup.cost(i, j);
    const bool crossing = j != to && used.count(j) > 0;
    return cost < 0.0 || !crossing ? cost : cost + crossingCost;
  });
  if (edge.path.empty())
    throw PrimaryRegionError(what + ": no path along the boundary between their " +
                             std::to_string(edge.primaries.size()) + " primary region(s)");
}

/// Traces the edges one after the other; while paths cross, traces each
/// again avoiding all the others.
void traceEdgePaths(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                    const std::vector<DualInfo> &infos, const DualIndexMap &index,
                    std::vector<PrimaryEdge> &edges) {
  constexpr int maxPasses = 3;
  for (int pass = 0; pass < maxPasses; ++pass) {
    for (std::size_t e = 0; e < edges.size(); ++e)
      traceEdgePath(mesh, primaryOf, infos, index, cornersInUse(mesh, infos, edges, e), edges[e]);
    if (!pathsCross(mesh, infos, edges))
      return;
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

/// The side of a patch from its bordering edges: its normal is along the one
/// axis none of them follows, towards the end of the box they are all on.
/// Anything else means the edge paths do not split the skin into box faces:
/// throws std::logic_error.
int patchSide(const std::array<bool, 12> &bordering) {
  std::array<int, 3> edgesAlong{};
  for (int k = 0; k < 12; ++k)
    edgesAlong[VoxelMeshCutter::boxEdgeAxis(k)] += bordering[k];
  if (std::count(edgesAlong.begin(), edgesAlong.end(), 0) != 1)
    throw std::logic_error("a skin patch is bordered by edges along " +
                           std::to_string(3 - std::count(edgesAlong.begin(), edgesAlong.end(), 0)) +
                           " axes instead of 2");

  const int normalAxis = static_cast<int>(std::find(edgesAlong.begin(), edgesAlong.end(), 0) -
                                          edgesAlong.begin());
  std::array<bool, 2> atEnd{};
  for (int k = 0; k < 12; ++k)
    if (bordering[k])
      atEnd[(VoxelMeshCutter::boxEdgeCorner(k) >> normalAxis) & 1] = true;
  if (atEnd[0] && atEnd[1])
    throw std::logic_error("a skin patch is bordered by edges at both ends of the box along its "
                           "normal axis");
  return 2 * normalAxis + static_cast<int>(atEnd[1]);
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
    for (const QuadId q : patch) {
      for (int e = 0; e < 4; ++e) {
        const auto [p, r] = adjacency.edge(q, e);
        const int k = boxEdgeAlong(p, r);
        if (k != -1)
          bordering[k] = true;
      }
    }

    const auto side = static_cast<VoxelMeshCutter::Face>(patchSide(bordering));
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

// --- Nodes ---------------------------------------------------------------------------

/// A set of face labels among -X, +X, -Y, +Y, -Z, +Z.
using Labels = unsigned;

Labels faceLabel(int axis, bool plus) { return 1u << (2 * axis + static_cast<int>(plus)); }

int labelCount(Labels labels) { return static_cast<int>(std::bitset<6>(labels).count()); }

/// Per dual region, the octants around its node filled by its boxes: bit o
/// for the octant on the +a side along each axis a whose bit is set in o.
/// The box having the region as corner k is in octant 7 - k.
std::vector<unsigned> filledOctants(const std::vector<Box> &boxes, std::size_t dualCount) {
  std::vector<unsigned> octants(dualCount, 0);
  for (const Box &box : boxes)
    for (int corner = 0; corner < 8; ++corner)
      octants[box[corner]] |= 1u << (7 ^ corner);
  return octants;
}

/// L(c): labels of the polycube's faces at corner c, each between a filled
/// octant and an empty one, facing the empty one.
Labels polycubeCornerLabels(unsigned octants) {
  Labels labels = 0;
  for (int octant = 0; octant < 8; ++octant)
    for (int axis = 0; axis < 3; ++axis) {
      const int across = octant ^ (1 << axis);
      if ((octants >> octant & 1u) && !(octants >> across & 1u))
        labels |= faceLabel(axis, ((octant >> axis) & 1) == 0);
    }
  return labels;
}

/// L(v) for every corner v of the region's voxels: labels of the region's
/// quads on the mesh's surface incident to v. Keys are VoxelMesh::cornerIndex.
std::map<Index, Labels> vertexLabels(const VoxelMesh &mesh, const MeshRegion &dual) {
  std::map<Index, Labels> labels;
  for (const VoxelId v : dual.voxels()) {
    const Index3 &cell = mesh.position(v);
    for (int c = 0; c < 8; ++c)
      labels.emplace(mesh.cornerIndex(cell + VoxelMesh::cubeCornerOffset(c)), 0);
    for (int axis = 0; axis < 3; ++axis)
      for (const bool plus : {false, true}) {
        if (mesh.neighbour(v, axisFromIndex(axis), plus ? 1 : -1) != EMPTY_VOXEL)
          continue;
        for (int c = 0; c < 8; ++c) {
          const Index3 offset = VoxelMesh::cubeCornerOffset(c);
          if (offset[axis] == static_cast<Index>(plus))
            labels[mesh.cornerIndex(cell + offset)] |= faceLabel(axis, plus);
        }
      }
  }
  return labels;
}

/// sc(v) = |L(v) ∩ L(c)| - |L(v) \ L(c)|.
int similarity(Labels vertex, Labels corner) {
  return labelCount(vertex & corner) - labelCount(vertex & ~corner);
}

/// Whether the region has a cell in every filled octant around grid corner
/// `corner`, so that each of its boxes gets some of it when it is split
/// through `corner`.
bool touchesFilledOctants(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                          const MeshRegion &dual, const Index3 &corner, unsigned octants) {
  unsigned touched = 0;
  mesh.forEachVoxelAroundCorner(corner, [&](VoxelId v, int cornerOfCell) {
    if (dualOf[v] == &dual)
      touched |= 1u << (7 ^ cornerOfCell);
  });
  return (touched & octants) == octants;
}

/// C(R): the corners of the region's voxels with the highest similarity to
/// its polycube corner, among those touching the region in every filled
/// octant if any does.
std::vector<Index3> nodeCandidates(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                                   const MeshRegion &dual, unsigned octants) {
  const Labels cornerLabels = polycubeCornerLabels(octants);
  std::map<Index, Labels> labels = vertexLabels(mesh, dual);
  std::map<Index, Labels> touching;
  for (const auto &[corner, vertex] : labels)
    if (touchesFilledOctants(mesh, dualOf, dual, mesh.cornerFromIndex(corner), octants))
      touching.emplace(corner, vertex);
  if (!touching.empty())
    labels = std::move(touching);

  std::vector<Index3> candidates;
  int best = std::numeric_limits<int>::min();
  for (const auto &[corner, vertex] : labels) {
    const int score = similarity(vertex, cornerLabels);
    if (score < best)
      continue;
    if (score > best)
      candidates.clear();
    best = score;
    candidates.push_back(mesh.cornerFromIndex(corner));
  }
  return candidates;
}

int findRoot(std::vector<int> &parent, int i) {
  while (parent[i] != i)
    i = parent[i] = parent[parent[i]];
  return i;
}

/// Z_axis: groups of dual regions joined by box edges along the two other
/// axes, which share the polycube coordinate along `axis`.
std::vector<std::vector<DualIndex>> zones(const std::vector<Box> &boxes, std::size_t dualCount,
                                          int axis) {
  std::vector<int> parent(dualCount);
  std::iota(parent.begin(), parent.end(), 0);
  for (const Box &box : boxes)
    for (int k = 0; k < 12; ++k) {
      const int edgeAxis = VoxelMeshCutter::boxEdgeAxis(k);
      if (edgeAxis == axis)
        continue;
      const int corner = VoxelMeshCutter::boxEdgeCorner(k);
      parent[findRoot(parent, box[corner])] = findRoot(parent, box[corner | (1 << edgeAxis)]);
    }

  std::map<int, std::vector<DualIndex>> zoneOfRoot;
  for (DualIndex d = 0; d < static_cast<DualIndex>(dualCount); ++d)
    zoneOfRoot[findRoot(parent, d)].push_back(d);
  std::vector<std::vector<DualIndex>> result;
  for (auto &[root, members] : zoneOfRoot)
    result.push_back(std::move(members));
  return result;
}

/// Middle, along `axis`, of the bounding box of all the zone's regions.
double zoneBoxMiddle(const std::vector<DualIndex> &zone, const std::vector<DualInfo> &infos,
                     int axis) {
  Index low = std::numeric_limits<Index>::max(), high = std::numeric_limits<Index>::min();
  for (const DualIndex d : zone) {
    low = std::min(low, infos[d].lo[axis]);
    high = std::max(high, infos[d].hi[axis]);
  }
  return 0.5 * static_cast<double>(low + high);
}

/// m(Z): the midpoint of the smallest interval I along `axis` holding a
/// candidate of every region of the zone. The candidates are sorted, and the
/// right end follows the left one as it moves over every coordinate in
/// increasing order. Of several smallest intervals, the one whose midpoint is
/// closest to `boxMiddle` (then the first).
double zoneMiddle(const std::vector<DualIndex> &zone,
                  const std::vector<std::vector<Index3>> &candidates, int axis,
                  double boxMiddle) {
  std::vector<std::pair<Index, std::size_t>> values; // (coordinate, member)
  for (std::size_t m = 0; m < zone.size(); ++m)
    for (const Index3 &candidate : candidates[zone[m]])
      values.emplace_back(candidate[axis], m);
  std::sort(values.begin(), values.end());

  std::vector<int> inInterval(zone.size(), 0);
  std::size_t covered = 0, right = 0;
  Index bestSize = std::numeric_limits<Index>::max();
  double bestMiddle = 0.0;
  for (std::size_t left = 0; left < values.size(); ++left) {
    for (; covered < zone.size() && right < values.size(); ++right)
      covered += inInterval[values[right].second]++ == 0;
    if (covered < zone.size())
      break;
    const Index low = values[left].first, high = values[right - 1].first;
    const double middle = 0.5 * static_cast<double>(low + high);
    if (high - low < bestSize ||
        (high - low == bestSize && std::abs(middle - boxMiddle) < std::abs(bestMiddle - boxMiddle))) {
      bestSize = high - low;
      bestMiddle = middle;
    }
    covered -= --inInterval[values[left].second] == 0;
  }
  return bestMiddle;
}

/// The candidate on the mesh's open surface closest to `target`, or the
/// closest of all if none is on it.
Index3 closestCandidate(const VoxelMesh &mesh, const std::vector<Index3> &candidates,
                        const Eigen::Vector3d &target) {
  for (const bool surfaceOnly : {true, false}) {
    const Index3 *best = nullptr;
    double bestDistance = std::numeric_limits<double>::infinity();
    for (const Index3 &candidate : candidates) {
      if (surfaceOnly && !onOpenSurface(mesh, candidate))
        continue;
      const double distance = (candidate.cast<double>().matrix() - target).squaredNorm();
      if (distance < bestDistance) {
        bestDistance = distance;
        best = &candidate;
      }
    }
    if (best)
      return *best;
  }
  throw std::logic_error("closestCandidate: no candidate");
}

void placeNodes(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                const std::vector<MeshRegion *> &duals, const std::vector<Box> &boxes,
                std::vector<DualInfo> &infos) {
  const std::vector<unsigned> octants = filledOctants(boxes, duals.size());
  std::vector<std::vector<Index3>> candidates;
  for (std::size_t d = 0; d < duals.size(); ++d)
    candidates.push_back(nodeCandidates(mesh, dualOf, *duals[d], octants[d]));

  for (int axis = 0; axis < 3; ++axis)
    for (const std::vector<DualIndex> &zone : zones(boxes, duals.size(), axis)) {
      const double middle = zoneMiddle(zone, candidates, axis, zoneBoxMiddle(zone, infos, axis));
      for (const DualIndex d : zone)
        infos[d].target[axis] = middle;
    }

  for (std::size_t d = 0; d < duals.size(); ++d)
    infos[d].node = closestCandidate(mesh, candidates[d], infos[d].target);
}

struct DualLayout {
  std::vector<DualInfo> infos;
  std::vector<Box> boxes;
};

DualLayout layOutDuals(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                       const std::vector<MeshRegion *> &duals) {
  DualLayout layout;
  layout.infos.resize(duals.size());
  for (std::size_t d = 0; d < duals.size(); ++d)
    collectBoundsAndNeighbours(mesh, dualOf, *duals[d], layout.infos[d]);
  layout.boxes = findBoxes(childLists(layout.infos, dualIndexMap(duals)));
  placeNodes(mesh, dualOf, duals, layout.boxes, layout.infos);
  return layout;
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

void VoxelMeshCutter::computePrimaryRegions() {
  const std::vector<MeshRegion *> duals = dualRegions();
  const DualIndexMap index = dualIndexMap(duals);
  const DualLayout layout = layOutDuals(mesh_, dual_.regionOf, duals);
  const std::vector<DualInfo> &infos = layout.infos;
  const std::vector<Box> &boxes = layout.boxes;
  const std::vector<CornerClaims> claims = claimCorners(boxes, duals.size());

  PrimaryStructure result = noPrimaryRegions();
  assignClaimedVoxels(mesh_, duals, infos, claims, result.primaryOf);
  result.unclaimedVoxels =
      static_cast<std::size_t>(std::count(result.primaryOf.begin(), result.primaryOf.end(), noBox));
  floodUnclaimedVoxels(mesh_, result.primaryOf);
  smoothInterfaces(mesh_, boxes, infos, result.primaryOf);
  std::vector<std::vector<VoxelId>> boxVoxels = voxelsOfBoxes(mesh_, boxes.size(), result.primaryOf);
  checkNodesInBoxes(mesh_, boxes, infos, result.primaryOf);

  result.regions = makePrimaryRegions(mesh_, boxes, duals, boxVoxels);
  result.edges = makeEdges(boxes, duals, result.regions);
  traceEdgePaths(mesh_, result.primaryOf, infos, index, result.edges);
  for (PrimaryRegion &primary : result.regions)
    labelSkinSides(mesh_, result.edges, primary);
  for (std::size_t d = 0; d < duals.size(); ++d)
    result.nodes.emplace(duals[d], infos[d].node);

  primary_ = std::move(result);
  primaryRegionError_.clear();
}

std::vector<VoxelMeshCutter::DualInfo> VoxelMeshCutter::dualInfos() {
  return layOutDuals(mesh_, dual_.regionOf, dualRegions()).infos;
}

VoxelMeshCutter::DualInfo VoxelMeshCutter::dualInfo(const MeshRegion &dual) {
  const std::vector<MeshRegion *> duals = dualRegions();
  const auto it = std::find(duals.begin(), duals.end(), &dual);
  if (it == duals.end())
    throw std::invalid_argument("VoxelMeshCutter::dualInfo: not a dual region");
  return dualInfos()[static_cast<std::size_t>(it - duals.begin())];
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
