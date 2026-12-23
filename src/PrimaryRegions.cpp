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
#include <set>
#include <numeric>
#include <queue>
#include <unordered_map>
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

/// Bit a: the region has a child and a parent along axis a, so its cutting
/// plane orthogonal to a is used.
unsigned splitAxes(const DualInfo &info) {
  unsigned axes = 0;
  for (int axis = 0; axis < 3; ++axis)
    if (!info.parents[axis].empty() && !info.children[axis].empty())
      axes |= 1u << axis;
  return axes;
}

/// The region's octants extended across the planes it does not use: along an
/// axis missing a child or a parent, all its boxes are on the same side, so
/// an unclaimed corner goes to the box of the claimed corner that only
/// differs from it along such axes (one at most).
CornerClaims extendClaims(const CornerClaims &claims, unsigned splitAxes) {
  CornerClaims extended = claims;
  for (int corner = 0; corner < 8; ++corner) {
    if (claims[corner] != noBox)
      continue;
    for (int claimed = 0; claimed < 8; ++claimed) {
      if (claims[claimed] == noBox || ((claimed ^ corner) & splitAxes) != 0)
        continue;
      if (extended[corner] != noBox)
        throw std::logic_error("extendClaims: two boxes extend into the same part of a dual region");
      extended[corner] = claims[claimed];
    }
  }
  return extended;
}

/// Each voxel to the box claiming its octant of its dual region, the octants
/// extended across the cutting planes the region does not use (extendClaims).
void assignClaimedVoxels(const VoxelMesh &mesh, const std::vector<MeshRegion *> &duals,
                         const std::vector<DualInfo> &infos,
                         const std::vector<CornerClaims> &claims, PerVoxel<std::int32_t> &primaryOf) {
  for (std::size_t d = 0; d < duals.size(); ++d) {
    const CornerClaims extended = extendClaims(claims[d], splitAxes(infos[d]));
    for (const VoxelId v : duals[d]->voxels())
      primaryOf[v] = extended[boxCornerOfCell(mesh.position(v), infos[d].node)];
  }
}

/// Around each internal node (its dual region has a child and a parent along
/// every axis), the voxel in the octant of each box having the node's dual
/// region as a corner goes to that box, whichever dual region it is in.
void claimNodeVoxels(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                     const std::vector<DualInfo> &infos, PerVoxel<std::int32_t> &primaryOf) {
  std::unordered_map<VoxelId, BoxIndex> claimed;
  for (BoxIndex b = 0; b < static_cast<BoxIndex>(boxes.size()); ++b)
    for (int corner = 0; corner < 8; ++corner) {
      const DualInfo &info = infos[boxes[b][corner]];
      if (splitAxes(info) != 7u)
        continue;
      const Index3 &node = info.node;
      const Index3 cell = node - Index3((corner >> 0) & 1, (corner >> 1) & 1, (corner >> 2) & 1);
      const VoxelId v = mesh.voxelAt(cell);
      if (v == EMPTY_VOXEL)
        continue;
      const auto [it, inserted] = claimed.try_emplace(v, b);
      if (!inserted && it->second != b)
        throw PrimaryRegionError("the voxel (" + std::to_string(cell[0]) + ", " +
                                 std::to_string(cell[1]) + ", " + std::to_string(cell[2]) +
                                 ") around the nodes is claimed by primary regions " +
                                 std::to_string(it->second) + " and " + std::to_string(b));
    }
  for (const auto &[v, b] : claimed)
    primaryOf[v] = b;
}

std::vector<std::vector<BoxIndex>> boxesOfDuals(const std::vector<Box> &boxes, std::size_t dualCount) {
  std::vector<std::vector<BoxIndex>> boxesOf(dualCount);
  for (BoxIndex b = 0; b < static_cast<BoxIndex>(boxes.size()); ++b)
    for (const DualIndex d : boxes[b])
      boxesOf[d].push_back(b);
  return boxesOf;
}

/// Whether each of the boxes owns one of the 8 voxels around the corner.
bool touchesAll(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf, const Index3 &corner,
                const std::vector<BoxIndex> &boxes) {
  return std::all_of(boxes.begin(), boxes.end(), [&](BoxIndex b) {
    for (int k = 0; k < 8; ++k) {
      const VoxelId v = mesh.voxelAt(corner - Index3(k & 1, (k >> 1) & 1, (k >> 2) & 1));
      if (v != EMPTY_VOXEL && primaryOf[v] == b)
        return true;
    }
    return false;
  });
}

/// The grid corner closest to the node, among the corners of the boxes'
/// voxels, that touches every one of the boxes.
Index3 closestCornerTouchingAll(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                                const Index3 &node, const std::vector<BoxIndex> &boxes) {
  double best = std::numeric_limits<double>::infinity();
  Index3 closest = node;
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v) {
    if (std::find(boxes.begin(), boxes.end(), primaryOf[v]) == boxes.end())
      continue;
    for (int k = 0; k < 8; ++k) {
      const Index3 corner = mesh.position(v) + Index3(k & 1, (k >> 1) & 1, (k >> 2) & 1);
      const double distance = (corner - node).cast<double>().square().sum();
      if (distance < best && touchesAll(mesh, primaryOf, corner, boxes)) {
        best = distance;
        closest = corner;
      }
    }
  }
  if (best == std::numeric_limits<double>::infinity())
    throw PrimaryRegionError("no grid corner touches every primary region of the node at " +
                             cornerString(node));
  return closest;
}

/// A node that does not touch every primary region it is a corner of moves
/// to the closest grid corner that does.
void moveNodesOntoInterfaces(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                             const PerVoxel<std::int32_t> &primaryOf, std::vector<DualInfo> &infos) {
  const std::vector<std::vector<BoxIndex>> boxesOf = boxesOfDuals(boxes, infos.size());
  for (std::size_t d = 0; d < infos.size(); ++d)
    if (!boxesOf[d].empty() && !touchesAll(mesh, primaryOf, infos[d].node, boxesOf[d]))
      infos[d].node = closestCornerTouchingAll(mesh, primaryOf, infos[d].node, boxesOf[d]);
}

/// The face-connected part of the voxels claimed by the box of `start`
/// containing it, marked in `visited`.
std::vector<VoxelId> claimedPart(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                                 VoxelId start, PerVoxel<char> &visited) {
  std::vector<VoxelId> part{start};
  visited[start] = 1;
  for (std::size_t i = 0; i < part.size(); ++i)
    for (const Axis axis : allAxes)
      for (const int dir : {-1, +1}) {
        const VoxelId n = mesh.neighbour(part[i], axis, dir);
        if (n != EMPTY_VOXEL && !visited[n] && primaryOf[n] == primaryOf[start]) {
          visited[n] = 1;
          part.push_back(n);
        }
      }
  return part;
}

/// Of the voxels claimed by each box, keeps only the largest face-connected
/// part; the others are left unclaimed, for the flood.
void keepLargestClaimedParts(const VoxelMesh &mesh, std::size_t boxCount,
                             PerVoxel<std::int32_t> &primaryOf) {
  std::vector<std::vector<std::vector<VoxelId>>> partsOf(boxCount);
  PerVoxel<char> visited(mesh, 0);
  for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    if (primaryOf[v] != noBox && !visited[v])
      partsOf[primaryOf[v]].push_back(claimedPart(mesh, primaryOf, v, visited));
  for (auto &parts : partsOf) {
    const auto largest = std::max_element(parts.begin(), parts.end(), [](const auto &x, const auto &y) {
      return x.size() < y.size();
    });
    for (auto it = parts.begin(); it != parts.end(); ++it)
      if (it != largest)
        for (const VoxelId v : *it)
          primaryOf[v] = noBox;
  }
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

Index3 unitStep(int axis) {
  Index3 step = Index3::Zero();
  step[axis] = 1;
  return step;
}

// --- Internal edges -------------------------------------------------------------

/// A box edge shared by 4 boxes, from the node of its low dual region to
/// the node of its high one along `axis`. boxSides[i] = (box, quadrant):
/// the box lies on the + side of other axis j when bit j of the quadrant
/// is set.
struct InternalEdge {
  DualIndex low = 0, high = 0;
  int axis = 0;
  std::vector<std::pair<BoxIndex, int>> boxSides;
};

std::vector<InternalEdge> findInternalEdges(const std::vector<Box> &boxes) {
  std::map<std::pair<DualIndex, DualIndex>, InternalEdge> edges;
  for (BoxIndex b = 0; b < static_cast<BoxIndex>(boxes.size()); ++b)
    for (int k = 0; k < 12; ++k) {
      const int axis = VoxelMeshCutter::boxEdgeAxis(k);
      const int corner = VoxelMeshCutter::boxEdgeCorner(k);
      InternalEdge &edge = edges[{boxes[b][corner], boxes[b][corner | (1 << axis)]}];
      edge.low = boxes[b][corner];
      edge.high = boxes[b][corner | (1 << axis)];
      edge.axis = axis;
      edge.boxSides.emplace_back(b, ~corner & 7);
    }
  std::vector<InternalEdge> internal;
  for (auto &[duals, edge] : edges)
    if (edge.boxSides.size() == 4)
      internal.push_back(std::move(edge));
  return internal;
}

/// Whether the 4 voxels around the grid edge from `low` along `axis` exist.
bool hasFourVoxels(const VoxelMesh &mesh, const Index3 &low, int axis) {
  for (const Index3 &cell : VoxelMesh::cellsAroundEdge(low, axisFromIndex(axis)))
    if (mesh.voxelAt(cell) == EMPTY_VOXEL)
      return false;
  return true;
}

/// Shortest path from `from` to `to` over grid edges with 4 voxels around,
/// where every second step at least goes along +axis, and the first and
/// last steps do. Steps along -axis are never taken.
std::vector<Index3> internalPath(const VoxelMesh &mesh, const Index3 &from, const Index3 &to,
                                 int axis) {
  // State: a corner and whether the step into it was off the axis.
  auto key = [&](const Index3 &c, bool off) { return 2 * mesh.cornerIndex(c) + (off ? 1 : 0); };
  std::unordered_map<Index, Index> parent;
  std::queue<std::pair<Index3, bool>> queue;
  const Index start = key(from, true);
  parent.emplace(start, start);
  queue.emplace(from, true);
  while (!queue.empty()) {
    const auto [corner, off] = queue.front();
    queue.pop();
    if ((corner == to).all() && !off) {
      std::vector<Index3> path;
      for (Index k = key(corner, off);; k = parent.at(k)) {
        path.push_back(mesh.cornerFromIndex(k / 2));
        if (k == start)
          break;
      }
      std::reverse(path.begin(), path.end());
      return path;
    }
    for (int stepAxis = 0; stepAxis < 3; ++stepAxis)
      for (const int sign : {1, -1}) {
        const bool along = stepAxis == axis;
        if ((along && sign < 0) || (!along && off))
          continue;
        const Index3 next = corner + sign * unitStep(stepAxis);
        if (!mesh.containsCorner(next) || !hasFourVoxels(mesh, sign > 0 ? corner : next, stepAxis))
          continue;
        if (parent.emplace(key(next, !along), key(corner, off)).second)
          queue.emplace(next, !along);
      }
  }
  throw PrimaryRegionError("no internal path between the nodes at " + cornerString(from) +
                           " and " + cornerString(to));
}

/// At every step of the path along +axis, the slice of the edge's two dual
/// regions at that step's layer, plus the 4 voxels around the step's grid
/// edge whatever their dual region, is split in 4 by that grid edge; each
/// voxel goes to the box of its quadrant. Returns the voxels set.
std::vector<VoxelId> fillAlongPath(const VoxelMesh &mesh, const std::vector<MeshRegion *> &duals,
                                   const InternalEdge &edge, const std::vector<Index3> &path,
                                   PerVoxel<std::int32_t> &primaryOf) {
  std::array<BoxIndex, 8> boxOfQuadrant;
  boxOfQuadrant.fill(noBox);
  for (const auto &[box, side] : edge.boxSides)
    boxOfQuadrant[side & ~(1 << edge.axis)] = box;
  std::vector<VoxelId> filled;
  for (std::size_t i = 0; i + 1 < path.size(); ++i) {
    const Index3 &low = path[i];
    if (!(path[i + 1] - low == unitStep(edge.axis)).all())
      continue;
    const auto assign = [&](VoxelId v) {
      const Index3 &cell = mesh.position(v);
      int quadrant = 0;
      for (int other = 0; other < 3; ++other)
        if (other != edge.axis && cell[other] >= low[other])
          quadrant |= 1 << other;
      primaryOf[v] = boxOfQuadrant[quadrant];
      filled.push_back(v);
    };
    for (const DualIndex d : {edge.low, edge.high})
      for (const VoxelId v : duals[d]->voxels())
        if (mesh.position(v)[edge.axis] == low[edge.axis])
          assign(v);
    for (const Index3 &cell : VoxelMesh::cellsAroundEdge(low, axisFromIndex(edge.axis)))
      if (const VoxelId v = mesh.voxelAt(cell); v != EMPTY_VOXEL)
        assign(v);
  }
  return filled;
}

PrimaryEdge asPrimaryEdge(const VoxelMesh &mesh, const std::vector<MeshRegion *> &duals,
                          const InternalEdge &edge, const std::vector<Index3> &path) {
  PrimaryEdge primaryEdge;
  primaryEdge.duals = {duals[edge.low], duals[edge.high]};
  primaryEdge.axis = axisFromIndex(edge.axis);
  for (const Index3 &corner : path)
    primaryEdge.path.push_back(mesh.cornerIndex(corner));
  for (const auto &[box, side] : edge.boxSides)
    primaryEdge.primaries.push_back(box);
  return primaryEdge;
}

/// Fills around a path between the nodes of every internal edge, adding
/// the paths to `paths`; returns the voxels set, which smoothing leaves
/// alone.
std::unordered_set<VoxelId> fillInternalEdges(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                                              const std::vector<MeshRegion *> &duals,
                                              const std::vector<DualInfo> &infos,
                                              PerVoxel<std::int32_t> &primaryOf,
                                              std::vector<PrimaryEdge> &paths) {
  std::unordered_set<VoxelId> filled;
  for (const InternalEdge &edge : findInternalEdges(boxes)) {
    const std::vector<Index3> path =
        internalPath(mesh, infos[edge.low].node, infos[edge.high].node, edge.axis);
    paths.push_back(asPrimaryEdge(mesh, duals, edge, path));
    for (const VoxelId v : fillAlongPath(mesh, duals, edge, path, primaryOf))
      filled.insert(v);
  }
  return filled;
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
                    const std::unordered_set<Index> &nodes, const std::unordered_set<VoxelId> &pinned,
                    PerVoxel<std::int32_t> &primaryOf)
      : mesh_(mesh), interface_(interface), nodes_(nodes), pinned_(pinned), primaryOf_(primaryOf),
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

  /// The primary region of the voxel at `cell` once v is swapped: noBox
  /// for an empty cell.
  std::int32_t regionAfterSwap(const Index3 &cell, VoxelId v) const {
    const VoxelId n = mesh_.voxelAt(cell);
    return n == v ? otherSide(v) : n == EMPTY_VOXEL ? noBox : primaryOf_[n];
  }

  /// Whether, once v is swapped, two voxels of one primary region touch only
  /// along one of v's 12 grid edges (the 2 other voxels around it are in
  /// other primary regions or empty).
  bool leavesEdgeContact(VoxelId v) const {
    const Index3 &cell = mesh_.position(v);
    for (int axis = 0; axis < 3; ++axis)
      for (int c = 0; c < 8; ++c) {
        const Index3 offset = VoxelMesh::cubeCornerOffset(c);
        if (offset[axis] != 0)
          continue;
        std::array<std::int32_t, 4> region;
        const auto cells = VoxelMesh::cellsAroundEdge(cell + offset, axisFromIndex(axis));
        for (int i = 0; i < 4; ++i)
          region[i] = regionAfterSwap(cells[i], v);
        // cellsAroundEdge: 0 and 3 are diagonal, so are 1 and 2.
        for (const auto &[a, b, x, y] : {std::array<int, 4>{0, 3, 1, 2}, std::array<int, 4>{1, 2, 0, 3}})
          if (region[a] != noBox && region[a] == region[b] && region[x] != region[a] &&
              region[y] != region[a])
            return true;
      }
    return false;
  }

  /// An interface voxel more than minDistance on the wrong side, touching no
  /// node, not assigned by an internal edge, and leaving no two voxels of a
  /// primary region touching only along an edge.
  bool isSwappable(VoxelId v) const {
    return isInterfaceVoxel(v) && !touchesANode(v) && !pinned_.count(v) &&
           wrongSideDistance(v) > minDistance && !leavesEdgeContact(v);
  }

  void push(VoxelId v) {
    if (isSwappable(v))
      queue_.emplace(wrongSideDistance(v), v);
  }

  const VoxelMesh &mesh_;
  const Interface &interface_;
  const std::unordered_set<Index> &nodes_;
  const std::unordered_set<VoxelId> &pinned_;
  PerVoxel<std::int32_t> &primaryOf_;
  std::array<Triangle, 2> triangles_;
  std::priority_queue<std::pair<double, VoxelId>> queue_; // farthest first
};

[[maybe_unused]] void smoothInterfaces(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                                       const std::vector<DualInfo> &infos,
                                       const std::unordered_set<VoxelId> &pinned,
                                       PerVoxel<std::int32_t> &primaryOf) {
  std::unordered_set<Index> nodes;
  for (const DualInfo &info : infos)
    nodes.insert(mesh.cornerIndex(info.node));
  for (const Interface &interface : findInterfaces(boxes, infos))
    InterfaceSmoother(mesh, interface, nodes, pinned, primaryOf).smooth();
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


/// The surface where the primary regions sharing an edge meet, as grid
/// edges: those on the skin of each of them (each owns some, but not all, of
/// the 4 cells around the grid edge). A grid edge is given by its lower corner.
class SharedSurface {
public:
  static constexpr double sharpReducer = 0.2;
  static constexpr double boundaryReducer = 0.5;

  SharedSurface(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                const std::vector<int> &sharing)
      : mesh_(mesh), primaryOf_(primaryOf), sharing_(sharing) {}

  bool contains(const Index3 &low, int axis) const {
    if (!mesh_.containsCorner(low) || !mesh_.containsCorner(low + unitStep(axis)))
      return false;
    const auto around = primariesAround(low, axis);
    for (const int primary : sharing_) {
      const auto owned = std::count(around.begin(), around.end(), primary);
      if (owned == 0 || owned == 4)
        return false;
    }
    return true;
  }

  /// Whether, in the skin of at least one primary region sharing the edge,
  /// the quads at the grid edge have distinct normals: the region does not
  /// own exactly 2 side by side cells of the 4 around it (in
  /// cellsAroundEdge's order, cells 0 and 3 are diagonal, as are 1 and 2).
  bool isSharp(const Index3 &low, int axis) const {
    const auto around = primariesAround(low, axis);
    for (const int primary : sharing_) {
      std::array<bool, 4> owned{};
      for (int n = 0; n < 4; ++n)
        owned[n] = around[n] == primary;
      const int count = static_cast<int>(std::count(owned.begin(), owned.end(), true));
      const bool flat = count == 2 && owned[0] != owned[3];
      if (!flat)
        return true;
    }
    return false;
  }

  /// Whether the grid edge is on the boundary of the voxel mesh: one of the
  /// 4 cells around it is empty or outside the grid.
  bool isOnMeshBoundary(const Index3 &low, int axis) const {
    const auto around = primariesAround(low, axis);
    return std::count(around.begin(), around.end(), noBox) > 0;
  }

  /// 1 minus the reducers of the grid edge (0.2 if sharp, 0.5 on the mesh's
  /// boundary), -1 off the surface.
  double cost(const Index3 &a, const Index3 &b) const {
    int axis = 0;
    while (a[axis] == b[axis])
      ++axis;
    const Index3 low = a.min(b);
    if (!contains(low, axis))
      return -1.0;
    return 1.0 - (isSharp(low, axis) ? sharpReducer : 0.0) -
           (isOnMeshBoundary(low, axis) ? boundaryReducer : 0.0);
  }

private:
  std::array<int, 4> primariesAround(const Index3 &low, int axis) const {
    std::array<int, 4> around;
    const auto cells = VoxelMesh::cellsAroundEdge(low, axisFromIndex(axis));
    for (int n = 0; n < 4; ++n) {
      const VoxelId v = mesh_.voxelAt(cells[n]);
      around[n] = v == EMPTY_VOXEL ? noBox : primaryOf_[v];
    }
    return around;
  }

  const VoxelMesh &mesh_;
  const PerVoxel<std::int32_t> &primaryOf_;
  const std::vector<int> &sharing_;
};

/// A signed direction among +X, -X, ..., as bit 2 * axis + (dir > 0).
using Directions = unsigned;

Directions directionBit(int axis, bool plus) { return 1u << (2 * axis + static_cast<int>(plus)); }

/// The direction of the unit grid step from `a` to its neighbour `b`.
Directions stepDirection(const Index3 &a, const Index3 &b) {
  int axis = 0;
  while (a[axis] == b[axis])
    ++axis;
  return directionBit(axis, b[axis] > a[axis]);
}

/// Per dual region: the parametric directions its edges leave its node in
/// (+axis at the low node, -axis at the high node).
std::vector<Directions> nodeDirections(const std::vector<PrimaryEdge> &edges,
                                       const DualIndexMap &index, std::size_t dualCount) {
  std::vector<Directions> directions(dualCount, 0);
  for (const PrimaryEdge &edge : edges) {
    const int axis = axisIndex(edge.axis);
    directions[index.at(edge.duals[0])] |= directionBit(axis, true);
    directions[index.at(edge.duals[1])] |= directionBit(axis, false);
  }
  return directions;
}

/// One end of an edge: its node, and the grid corner one step from it in the
/// edge's direction (+axis at the low node, -axis at the high node).
struct EdgeEnd {
  int dual;
  Index3 node;
  Index3 step;
};

EdgeEnd edgeEnd(const std::vector<DualInfo> &infos, const DualIndexMap &index,
                const PrimaryEdge &edge, bool atLow) {
  const int dual = index.at(edge.duals[atLow ? 0 : 1]);
  const Index3 offset = unitStep(axisIndex(edge.axis));
  const Index3 &node = infos[dual].node;
  if (atLow)
    return {dual, node, node + offset};
  return {dual, node, node - offset};
}

/// Per pre-allocated grid corner: the edges reserving it.
using Reservations = std::unordered_map<Index, std::vector<const PrimaryEdge *>>;

/// Whether the step from the node in the edge's direction is on the surface
/// shared by the edge's primary regions: then it is pre-allocated for it.
bool hasOwnStep(const VoxelMesh &mesh, const SharedSurface &surface, const EdgeEnd &end) {
  return mesh.containsCorner(end.step) && surface.cost(end.node, end.step) >= 0;
}

bool isReservedByAnother(const Reservations &reservations, Index corner, const PrimaryEdge &edge) {
  const auto it = reservations.find(corner);
  if (it == reservations.end())
    return false;
  return std::any_of(it->second.begin(), it->second.end(),
                     [&](const PrimaryEdge *other) { return other != &edge; });
}

/// Shortest path on the shared surface of the edge from the low node to the
/// high one, through no grid corner taken by another path or pre-allocated
/// for another edge. At each node, it takes its pre-allocated step if it has
/// one, or else any step on the shared surface in a direction of none of the
/// node's edges.
void traceEdgePath(const VoxelMesh &mesh, const SharedSurface &surface,
                   const std::vector<DualInfo> &infos, const DualIndexMap &index,
                   const std::unordered_set<Index> &taken, const Reservations &reservations,
                   const std::vector<Directions> &directions, PrimaryEdge &edge) {
  const EdgeEnd low = edgeEnd(infos, index, edge, true), high = edgeEnd(infos, index, edge, false);
  const std::string what = "edge between the nodes of dual regions " + std::to_string(low.dual) +
                           " and " + std::to_string(high.dual);
  if ((low.node == high.node).all())
    throw PrimaryRegionError(what + ": both nodes are the same grid corner");

  const Index from = mesh.cornerIndex(low.node), to = mesh.cornerIndex(high.node);
  const bool lowFixed = hasOwnStep(mesh, surface, low), highFixed = hasOwnStep(mesh, surface, high);
  if (lowFixed && (low.step == high.node).all()) {
    edge.path = {from, to};
    return;
  }
  const auto unusable = [&](Index corner) {
    return taken.count(corner) || isReservedByAnother(reservations, corner, edge);
  };
  const Index start = lowFixed ? mesh.cornerIndex(low.step) : from;
  const Index end = highFixed ? mesh.cornerIndex(high.step) : to;
  if ((lowFixed && unusable(start)) || (highFixed && unusable(end)))
    throw PrimaryRegionError(what + ": its pre-allocated first or last grid corner is taken by "
                                    "another path or pre-allocated for another edge");

  std::vector<Index> inner{start};
  if (start != end)
    inner = shortestPath(VoxelCornerGraph{mesh}, start, end, [&](Index i, Index j) {
      const Index3 a = mesh.cornerFromIndex(i), b = mesh.cornerFromIndex(j);
      if (i == from && (stepDirection(a, b) & directions[low.dual]))
        return -1.0;
      if (j == to && (stepDirection(b, a) & directions[high.dual]))
        return -1.0;
      if (j != end && (j == from || j == to || unusable(j)))
        return -1.0;
      return surface.cost(a, b);
    });
  if (inner.empty())
    throw PrimaryRegionError(what + ": no path on the surface shared by their " +
                             std::to_string(edge.primaries.size()) +
                             " primary region(s) avoiding the other paths and the corners "
                             "pre-allocated for the other edges");
  edge.path.clear();
  if (lowFixed)
    edge.path.push_back(from);
  edge.path.insert(edge.path.end(), inner.begin(), inner.end());
  if (highFixed)
    edge.path.push_back(to);
}

/// The edges from the shortest to the longest (Euclidean distance between
/// their nodes; ties: first in `edges`), each avoiding the grid corners of
/// the paths traced before it and those pre-allocated for the other edges.
void traceEdgePaths(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                    const std::vector<DualInfo> &infos, const DualIndexMap &index,
                    std::vector<PrimaryEdge> &edges) {
  auto length = [&](const PrimaryEdge &edge) {
    const Index3 d = infos[index.at(edge.duals[1])].node - infos[index.at(edge.duals[0])].node;
    return d.cast<double>().matrix().norm();
  };
  std::vector<std::size_t> order(edges.size());
  std::iota(order.begin(), order.end(), 0);
  // Internal edges (shared by 4 primary regions) first, each group from the
  // shortest to the longest.
  auto isBoundary = [&](const PrimaryEdge &edge) { return edge.primaries.size() < 4; };
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    return std::make_pair(isBoundary(edges[a]), length(edges[a])) <
           std::make_pair(isBoundary(edges[b]), length(edges[b]));
  });

  std::vector<SharedSurface> surfaces;
  surfaces.reserve(edges.size());
  Reservations reservations;
  for (const PrimaryEdge &edge : edges) {
    surfaces.emplace_back(mesh, primaryOf, edge.primaries);
    for (const bool atLow : {true, false}) {
      const EdgeEnd end = edgeEnd(infos, index, edge, atLow);
      if (hasOwnStep(mesh, surfaces.back(), end))
        reservations[mesh.cornerIndex(end.step)].push_back(&edge);
    }
  }
  const std::vector<Directions> directions = nodeDirections(edges, index, infos.size());
  // Only boundary paths avoid, and take, the corners of the other boundary
  // paths.
  const std::unordered_set<Index> none;
  std::unordered_set<Index> taken;
  for (const std::size_t e : order) {
    const bool boundary = isBoundary(edges[e]);
    traceEdgePath(mesh, surfaces[e], infos, index, boundary ? taken : none, reservations,
                  directions, edges[e]);
    if (boundary)
      taken.insert(edges[e].path.begin(), edges[e].path.end());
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
/// each patch a box side. A patch whose side cannot be found is left
/// Unlabelled; returns why (empty if every patch got a side).
std::string labelSkinSides(const VoxelMesh &mesh, const std::vector<PrimaryEdge> &edges,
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

  primary.skinFaces.assign(skin.cellCount(), VoxelMeshCutter::Unlabelled);
  std::string error;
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

    VoxelMeshCutter::Face side = VoxelMeshCutter::Unlabelled;
    try {
      side = static_cast<VoxelMeshCutter::Face>(patchSide(bordering));
    } catch (const std::logic_error &e) {
      if (error.empty())
        error = e.what();
    }
    for (const QuadId q : patch) {
      primary.skinFaces[q] = side;
      labelled[q] = 1;
    }
  }
  return error;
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

/// Per dual region, the octants around its node filled by its boxes: bit o
/// for the octant on the +a side along each axis a whose bit is set in o,
/// on the -a side otherwise. This is O(c).
/// The box having the region as corner k is in octant 7 - k.
std::vector<unsigned> filledOctants(const std::vector<Box> &boxes, std::size_t dualCount) {
  std::vector<unsigned> octants(dualCount, 0);
  for (const Box &box : boxes)
    for (int corner = 0; corner < 8; ++corner)
      octants[box[corner]] |= 1u << (7 ^ corner);
  return octants;
}

/// O(v): the voxels of the mesh around grid corner v, as octants (same bit
/// order as filledOctants). Cells outside the grid are empty.
unsigned vertexOctants(const VoxelMesh &mesh, const Index3 &corner) {
  unsigned octants = 0;
  for (int octant = 0; octant < 8; ++octant) {
    Index3 cell = corner;
    for (int axis = 0; axis < 3; ++axis)
      if (((octant >> axis) & 1) == 0)
        cell[axis] -= 1;
    if (mesh.voxelAt(cell) != EMPTY_VOXEL)
      octants |= 1u << octant;
  }
  return octants;
}

/// sc(v): twice the number of octants on which O(v) and O(c) agree, minus
/// the number of octants filled in O(c) but empty in O(v); -8 to 16.
int similarity(unsigned vertexOctants, unsigned cornerOctants) {
  const int agreeing = 8 - static_cast<int>(std::bitset<8>(vertexOctants ^ cornerOctants).count());
  const int missing = static_cast<int>(std::bitset<8>(cornerOctants & ~vertexOctants).count());
  return 2 * agreeing - missing;
}

/// The corners of the region's voxels, as VoxelMesh::cornerIndex, sorted.
std::set<Index> regionCorners(const VoxelMesh &mesh, const MeshRegion &dual) {
  std::set<Index> corners;
  for (const VoxelId v : dual.voxels())
    for (int c = 0; c < 8; ++c)
      corners.insert(mesh.cornerIndex(mesh.position(v) + VoxelMesh::cubeCornerOffset(c)));
  return corners;
}

/// C(R): the corners of the region's voxels with the highest similarity to
/// its polycube corner.
std::vector<Index3> nodeCandidates(const VoxelMesh &mesh, const MeshRegion &dual,
                                   unsigned octants) {
  std::vector<Index3> candidates;
  int best = std::numeric_limits<int>::min();
  for (const Index index : regionCorners(mesh, dual)) {
    const Index3 corner = mesh.cornerFromIndex(index);
    const int score = similarity(vertexOctants(mesh, corner), octants);
    if (score < best)
      continue;
    if (score > best)
      candidates.clear();
    best = score;
    candidates.push_back(corner);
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
    candidates.push_back(nodeCandidates(mesh, *duals[d], octants[d]));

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
  std::vector<DualInfo> infos = layout.infos;
  const std::vector<Box> &boxes = layout.boxes;
  const std::vector<CornerClaims> claims = claimCorners(boxes, duals.size());

  PrimaryStructure result = noPrimaryRegions();
  for (std::size_t d = 0; d < duals.size(); ++d)
    result.nodes.emplace(duals[d], infos[d].node);
  // What is built is kept even on failure, so that the failed state can be
  // exported (skin patches with no side are Unlabelled).
  std::string skinError;
  try {
    assignClaimedVoxels(mesh_, duals, infos, claims, result.primaryOf);
    claimNodeVoxels(mesh_, boxes, infos, result.primaryOf);
    keepLargestClaimedParts(mesh_, boxes.size(), result.primaryOf);
    result.claimedPrimaryOf = result.primaryOf;
    result.unclaimedVoxels = static_cast<std::size_t>(
        std::count(result.primaryOf.begin(), result.primaryOf.end(), noBox));
    floodUnclaimedVoxels(mesh_, result.primaryOf);
    [[maybe_unused]] const std::unordered_set<VoxelId> aroundInternalEdges =
        fillInternalEdges(mesh_, boxes, duals, infos, result.primaryOf, result.internalPaths);
#ifndef HEXCENTRIC_NO_SMOOTHING
    smoothInterfaces(mesh_, boxes, infos, aroundInternalEdges, result.primaryOf);
#endif
    moveNodesOntoInterfaces(mesh_, boxes, result.primaryOf, infos);
    for (std::size_t d = 0; d < duals.size(); ++d)
      result.nodes[duals[d]] = infos[d].node;
    std::vector<std::vector<VoxelId>> boxVoxels =
        voxelsOfBoxes(mesh_, boxes.size(), result.primaryOf);

    result.regions = makePrimaryRegions(mesh_, boxes, duals, boxVoxels);
    result.edges = makeEdges(boxes, duals, result.regions);
    traceEdgePaths(mesh_, result.primaryOf, infos, index, result.edges);
    for (PrimaryRegion &primary : result.regions) {
      const std::string error = labelSkinSides(mesh_, result.edges, primary);
      if (skinError.empty())
        skinError = error;
    }
  } catch (...) {
    primary_ = std::move(result);
    throw;
  }
  primary_ = std::move(result);
  primaryRegionError_.clear();
  if (!skinError.empty())
    throw std::logic_error(skinError);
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

VoxelField<std::int32_t> VoxelMeshCutter::claimedPrimaryRegionField() const {
  VoxelField<std::int32_t> field(mesh_, -1);
  for (VoxelId v = 0; v < mesh_.voxelCount(); ++v)
    field(mesh_.position(v)) = primary_.claimedPrimaryOf[v];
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
