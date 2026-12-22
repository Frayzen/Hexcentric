// Primary regions of VoxelMeshCutter: boxes of 8 dual regions, their voxels,
// nodes, edges and skin sides (doc/algorithm.typ, "Primary regions").

#include "VoxelMeshCutter.hpp"

#include "Flooder.hpp"
#include "QuadMeshAdjacency.hpp"
#include "ShortestPath.hpp"

#include <algorithm>
#include <bitset>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <set>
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

/// Throws if a dual region is the same corner of two boxes.
void checkCornersClaimedOnce(const std::vector<Box> &boxes, std::size_t dualCount) {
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
}

// --- Voxels of the boxes -------------------------------------------------------

/// Bit a: the region has a child and a parent along axis a, so its cutting
/// plane orthogonal to a is used.
unsigned splitAxes(const DualInfo &info) {
  unsigned axes = 0;
  for (int axis = 0; axis < 3; ++axis)
    if (!info.parents[axis].empty() && !info.children[axis].empty())
      axes |= 1u << axis;
  return axes;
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
                                              const std::vector<std::array<int, 12>> &boxEdges,
                                              std::vector<std::vector<VoxelId>> &boxVoxels) {
  std::vector<PrimaryRegion> primaries(boxes.size());
  for (std::size_t b = 0; b < boxes.size(); ++b) {
    primaries[b].region = std::make_unique<MeshRegion>(mesh, std::move(boxVoxels[b]));
    primaries[b].edges = boxEdges[b];
    for (int corner = 0; corner < 8; ++corner)
      primaries[b].duals[corner] = duals[boxes[b][corner]];
  }
  return primaries;
}

// --- Interfaces -------------------------------------------------------------------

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

/// Whether triangle `t` and the unit cube centred on `center` overlap
/// (separating axis test: the cube's 3 axes, the triangle's normal, and the 9
/// cross products of their edges).
bool overlapsCube(const Triangle &t, const Vec3d &center) {
  const std::array<Vec3d, 3> v{t[0] - center, t[1] - center, t[2] - center};
  const std::array<Vec3d, 3> edge{v[1] - v[0], v[2] - v[1], v[0] - v[2]};
  auto separates = [&](const Vec3d &axis) {
    if (axis.squaredNorm() < 1e-12)
      return false;
    double low = std::numeric_limits<double>::infinity(), high = -low;
    for (const Vec3d &p : v) {
      low = std::min(low, p.dot(axis));
      high = std::max(high, p.dot(axis));
    }
    const double radius = 0.5 * axis.cwiseAbs().sum();
    return low > radius || high < -radius;
  };
  for (int a = 0; a < 3; ++a)
    if (separates(Vec3d::Unit(a)))
      return false;
  if (separates(edge[0].cross(edge[1])))
    return false;
  for (int a = 0; a < 3; ++a)
    for (const Vec3d &e : edge)
      if (separates(Vec3d::Unit(a).cross(e)))
        return false;
  return true;
}

/// Whether `p` is below triangle `t`'s plane along `axis` (lower coordinate
/// than the plane at its position on the other two axes).
bool isBelow(const Vec3d &p, const Triangle &t, int axis) {
  Vec3d normal = (t[1] - t[0]).cross(t[2] - t[0]);
  if (normal[axis] < 0)
    normal = -normal;
  return (p - t[0]).dot(normal) < 0;
}

/// Grid corners a voxel may not touch to be given by an interface: the nodes
/// and the corners of the edge paths.
std::unordered_set<Index> fixedCorners(const VoxelMesh &mesh, const std::vector<DualInfo> &infos,
                                       const std::vector<PrimaryEdge> &edges) {
  std::unordered_set<Index> fixed;
  for (const DualInfo &info : infos)
    fixed.insert(mesh.cornerIndex(info.node));
  for (const PrimaryEdge &edge : edges)
    fixed.insert(edge.path.begin(), edge.path.end());
  return fixed;
}

bool touchesAny(const VoxelMesh &mesh, VoxelId v, const std::unordered_set<Index> &corners) {
  for (int c = 0; c < 8; ++c)
    if (corners.count(mesh.cornerIndex(mesh.position(v) + VoxelMesh::cubeCornerOffset(c))))
      return true;
  return false;
}

/// For every side shared by two boxes, its 4 nodes split into 2 triangles
/// (smallest area); each voxel still in no box that a triangle crosses goes
/// to the lower box if its center is below the triangle along the side's
/// axis, else to the upper one, and its neighbour on the other side along
/// that axis goes to the other box. Voxels already in a box or touching a
/// node or an edge path are left out.
void assignInterfaces(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                      const std::vector<DualInfo> &infos, const std::vector<PrimaryEdge> &edges,
                      PerVoxel<std::int32_t> &primaryOf) {
  const std::unordered_set<Index> fixed = fixedCorners(mesh, infos, edges);
  for (const Interface &interface : findInterfaces(boxes, infos))
    for (const Triangle &triangle : splitQuad(interface.nodes)) {
      Vec3d low = triangle[0], high = triangle[0];
      for (const Vec3d &p : triangle) {
        low = low.cwiseMin(p);
        high = high.cwiseMax(p);
      }
      auto claim = [&](VoxelId v, BoxIndex box) {
        if (v != EMPTY_VOXEL && primaryOf[v] == noBox && !touchesAny(mesh, v, fixed))
          primaryOf[v] = box;
      };
      for (Index z = static_cast<Index>(std::floor(low[2])) - 1; z <= static_cast<Index>(high[2]); ++z)
        for (Index y = static_cast<Index>(std::floor(low[1])) - 1; y <= static_cast<Index>(high[1]); ++y)
          for (Index x = static_cast<Index>(std::floor(low[0])) - 1; x <= static_cast<Index>(high[0]); ++x) {
            const VoxelId v = mesh.voxelAt(Index3(x, y, z));
            if (v == EMPTY_VOXEL || primaryOf[v] != noBox || touchesAny(mesh, v, fixed))
              continue;
            const Vec3d center = Index3(x, y, z).cast<double>().matrix().array() + 0.5;
            if (!overlapsCube(triangle, center))
              continue;
            const bool below = isBelow(center, triangle, interface.axis);
            claim(v, below ? interface.low : interface.high);
            claim(mesh.neighbour(v, axisFromIndex(interface.axis), below ? 1 : -1),
                  below ? interface.high : interface.low);
          }
    }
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
/// boxEdges[b][k]: the edge of box b's edge k.
std::vector<PrimaryEdge> makeEdges(const std::vector<Box> &boxes,
                                   const std::vector<MeshRegion *> &duals,
                                   std::vector<std::array<int, 12>> &boxEdges) {
  std::vector<PrimaryEdge> edges;
  std::map<std::pair<int, int>, int> edgeOfDuals;
  boxEdges.assign(boxes.size(), {});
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
      boxEdges[b][k] = it->second;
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

/// The axis of the unit grid step between neighbours `a` and `b`.
int stepAxis(const Index3 &a, const Index3 &b) {
  int axis = 0;
  while (a[axis] == b[axis])
    ++axis;
  return axis;
}

/// How many of the 4 cells around the grid edge between neighbours `a` and
/// `b` are voxels.
int voxelsAroundEdge(const VoxelMesh &mesh, const Index3 &a, const Index3 &b) {
  int filled = 0;
  for (const Index3 &cell : VoxelMesh::cellsAroundEdge(a.min(b), axisFromIndex(stepAxis(a, b))))
    filled += mesh.voxelAt(cell) != EMPTY_VOXEL;
  return filled;
}

/// Grid edges usable by the paths: on or inside the mesh.
bool isInMesh(const VoxelMesh &mesh, const Index3 &a, const Index3 &b) {
  return mesh.containsCorner(a) && mesh.containsCorner(b) && voxelsAroundEdge(mesh, a, b) > 0;
}

/// A signed direction among +X, -X, ..., as bit 2 * axis + (dir > 0).
using Directions = unsigned;

Directions directionBit(int axis, bool plus) { return 1u << (2 * axis + static_cast<int>(plus)); }

/// The direction of the unit grid step from `a` to its neighbour `b`.
Directions stepDirection(const Index3 &a, const Index3 &b) {
  const int axis = stepAxis(a, b);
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

/// Per quadrant around an edge (bit 0: + side along the first other axis,
/// bit 1: along the second), the box sharing the edge there, or noBox.
std::array<BoxIndex, 4> quadrantBoxes(const PrimaryEdge &edge, int e,
                                      const std::vector<std::array<int, 12>> &boxEdges) {
  std::array<BoxIndex, 4> boxes;
  boxes.fill(noBox);
  const int axis = axisIndex(edge.axis);
  for (const int b : edge.primaries)
    for (int k = 0; k < 12; ++k) {
      if (boxEdges[b][k] != e)
        continue;
      // The box is on the + side of its edge along an axis where the edge is
      // at the box's low end.
      const int corner = VoxelMeshCutter::boxEdgeCorner(k);
      const int first = (axis + 1) % 3, second = (axis + 2) % 3;
      const int quadrant =
          static_cast<int>(((corner >> first) & 1) == 0) | static_cast<int>(((corner >> second) & 1) == 0) << 1;
      boxes[quadrant] = b;
    }
  return boxes;
}

/// The two axes other than `axis`, in the order of the quadrant bits.
std::array<int, 2> otherAxes(int axis) { return {(axis + 1) % 3, (axis + 2) % 3}; }

/// The outward normals of the surface around a line along `axis`, given
/// which of its 4 quadrants are filled (bit q of `filled`; quadrant bit 0: +
/// side along the first other axis, bit 1: along the second): between a
/// filled quadrant and an empty one, pointing to the empty one.
Directions surfaceNormals(unsigned filled, int axis) {
  const std::array<int, 2> others = otherAxes(axis);
  Directions normals = 0;
  for (int q = 0; q < 4; ++q)
    for (int i = 0; i < 2; ++i) {
      const int across = q ^ (1 << i);
      if (((filled >> q) & 1u) && !((filled >> across) & 1u))
        normals |= directionBit(others[i], ((q >> i) & 1) == 0);
    }
  return normals;
}

/// C(E): the normals of the polycube's faces along the edge, from which of
/// the 4 boxes around it exist.
Directions edgeNormals(const PrimaryEdge &edge, int e,
                       const std::vector<std::array<int, 12>> &boxEdges) {
  const std::array<BoxIndex, 4> boxes = quadrantBoxes(edge, e, boxEdges);
  unsigned filled = 0;
  for (int q = 0; q < 4; ++q)
    filled |= static_cast<unsigned>(boxes[q] != noBox) << q;
  return surfaceNormals(filled, axisIndex(edge.axis));
}

/// C(e): the normals of the mesh's boundary quads at the grid edge between
/// neighbours `a` and `b`.
Directions gridEdgeNormals(const VoxelMesh &mesh, const Index3 &a, const Index3 &b) {
  const int axis = stepAxis(a, b);
  const std::array<int, 2> others = otherAxes(axis);
  const Index3 low = a.min(b);
  unsigned filled = 0;
  for (int q = 0; q < 4; ++q) {
    Index3 cell = low;
    cell[others[0]] -= 1 - (q & 1);
    cell[others[1]] -= 1 - ((q >> 1) & 1);
    filled |= static_cast<unsigned>(mesh.voxelAt(cell) != EMPTY_VOXEL) << q;
  }
  return surfaceNormals(filled, axis);
}

int countBits(Directions d) { return __builtin_popcount(d); }

Eigen::Vector3d midpoint(const Index3 &a, const Index3 &b) {
  return 0.5 * (a + b).cast<double>().matrix();
}

/// Distance from `p` to the line through the two corners (to the corner if
/// they are the same).
double distanceToLine(const Eigen::Vector3d &p, const std::array<Index3, 2> &line) {
  const Eigen::Vector3d a = line[0].cast<double>().matrix(), b = line[1].cast<double>().matrix();
  const Eigen::Vector3d direction = b - a;
  if (direction.squaredNorm() == 0)
    return (p - a).norm();
  return direction.cross(p - a).norm() / direction.norm();
}

/// How an edge's path is traced. An internal path (an internal node at one
/// end) goes on or inside the mesh, every move costs 1, and inside the mesh
/// every second move at least goes along the edge. A boundary path goes on
/// the mesh's boundary, a move along e costs the distance from the middle of
/// e to the line through the two nodes + card(C(E)) - card(C(e) n C(E)) +
/// card(C(e) \ C(E)), and it goes through no surface corner of another path.
struct PathRule {
  bool internal = false;
  Directions normals = 0; // C(E)
  std::array<Index3, 2> nodes; // the edge's two nodes

  bool allows(const VoxelMesh &mesh, const Index3 &a, const Index3 &b) const {
    if (!isInMesh(mesh, a, b))
      return false;
    return internal || voxelsAroundEdge(mesh, a, b) < 4;
  }
  double cost(const VoxelMesh &mesh, const Index3 &a, const Index3 &b) const {
    if (internal)
      return 1.0;
    const Directions around = gridEdgeNormals(mesh, a, b);
    return distanceToLine(midpoint(a, b), nodes) + countBits(normals) -
           countBits(around & normals) + countBits(around & ~normals);
  }
  bool alternates(const VoxelMesh &mesh, const Index3 &a, const Index3 &b) const {
    return internal && voxelsAroundEdge(mesh, a, b) == 4;
  }
};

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

/// Whether the edge's path may take the step from the node in the edge's
/// direction: then it is pre-allocated for the edge.
bool hasOwnStep(const VoxelMesh &mesh, const PathRule &rule, const EdgeEnd &end) {
  return rule.allows(mesh, end.node, end.step);
}

/// Per pre-allocated grid corner: the edges reserving it.
using Reservations = std::unordered_map<Index, std::vector<const PrimaryEdge *>>;

bool isReservedByAnother(const Reservations &reservations, Index corner, const PrimaryEdge &edge) {
  const auto it = reservations.find(corner);
  if (it == reservations.end())
    return false;
  return std::any_of(it->second.begin(), it->second.end(),
                     [&](const PrimaryEdge *other) { return other != &edge; });
}

/// Dijkstra over (grid corner, whether the last move had to be followed by
/// one along the edge): with an internal rule, a move inside the mesh off
/// the edge's direction (+axis) may not follow another one. `forbidden(a, b)`
/// excludes moves.
template <typename Forbidden>
std::vector<Index> cheapestPath(const VoxelMesh &mesh, const PathRule &rule, int axis, Index start,
                                Index end, Forbidden &&forbidden) {
  using State = std::int64_t; // 2 * corner + offDirection
  std::unordered_map<State, double> distance{{2 * start, 0.0}};
  std::unordered_map<State, State> previous;
  std::priority_queue<std::pair<double, State>, std::vector<std::pair<double, State>>,
                      std::greater<>>
      queue;
  queue.emplace(0.0, 2 * start);
  while (!queue.empty()) {
    const auto [d, state] = queue.top();
    queue.pop();
    if (d > distance[state])
      continue;
    const Index corner = state / 2;
    if (corner == end) {
      std::vector<Index> path{corner};
      for (State s = state; s != 2 * start;) {
        s = previous.at(s);
        path.push_back(s / 2);
      }
      std::reverse(path.begin(), path.end());
      return path;
    }
    const Index3 a = mesh.cornerFromIndex(corner);
    for (int moveAxis = 0; moveAxis < 3; ++moveAxis)
      for (const int dir : {-1, 1}) {
        Index3 b = a;
        b[moveAxis] += dir;
        if (!rule.allows(mesh, a, b) || forbidden(a, b))
          continue;
        const bool alongEdge = moveAxis == axis && dir > 0;
        const bool offDirection = !alongEdge && rule.alternates(mesh, a, b);
        if (offDirection && state % 2 == 1)
          continue;
        const double next = d + rule.cost(mesh, a, b);
        const State to = 2 * mesh.cornerIndex(b) + static_cast<State>(offDirection);
        const auto it = distance.find(to);
        if (it != distance.end() && it->second <= next)
          continue;
        distance[to] = next;
        previous[to] = state;
        queue.emplace(next, to);
      }
  }
  return {};
}

/// Cheapest path from the low node to the high one under the edge's rule,
/// through no grid corner pre-allocated for another edge (and, for a
/// boundary path, no surface corner taken by another path). At each node, it
/// takes its pre-allocated step if it has one, or else any step in a
/// direction of none of the node's edges.
void traceEdgePath(const VoxelMesh &mesh, const PathRule &rule, const std::vector<DualInfo> &infos,
                   const DualIndexMap &index, const std::unordered_set<Index> &taken,
                   const Reservations &reservations, const std::vector<Directions> &directions,
                   PrimaryEdge &edge) {
  const EdgeEnd low = edgeEnd(infos, index, edge, true), high = edgeEnd(infos, index, edge, false);
  const std::string what = std::string(rule.internal ? "internal" : "boundary") +
                           " edge between the nodes of dual regions " + std::to_string(low.dual) +
                           " and " + std::to_string(high.dual);
  if ((low.node == high.node).all())
    throw PrimaryRegionError(what + ": both nodes are the same grid corner");

  const Index from = mesh.cornerIndex(low.node), to = mesh.cornerIndex(high.node);
  const bool lowFixed = hasOwnStep(mesh, rule, low), highFixed = hasOwnStep(mesh, rule, high);
  if (lowFixed && (low.step == high.node).all()) {
    edge.path = {from, to};
    return;
  }
  const auto unusable = [&](Index corner) {
    if (isReservedByAnother(reservations, corner, edge))
      return true;
    return !rule.internal && taken.count(corner) && onOpenSurface(mesh, mesh.cornerFromIndex(corner));
  };
  const Index start = lowFixed ? mesh.cornerIndex(low.step) : from;
  const Index end = highFixed ? mesh.cornerIndex(high.step) : to;
  if ((lowFixed && unusable(start)) || (highFixed && unusable(end)))
    throw PrimaryRegionError(what + ": its pre-allocated first or last grid corner is taken by "
                                    "another path or pre-allocated for another edge");

  std::vector<Index> inner{start};
  if (start != end)
    inner = cheapestPath(mesh, rule, axisIndex(edge.axis), start, end,
                         [&](const Index3 &a, const Index3 &b) {
                           const Index i = mesh.cornerIndex(a), j = mesh.cornerIndex(b);
                           if (i == from && (stepDirection(a, b) & directions[low.dual]))
                             return true;
                           if (j == to && (stepDirection(b, a) & directions[high.dual]))
                             return true;
                           return j != end && (j == from || j == to || unusable(j));
                         });
  if (inner.empty())
    throw PrimaryRegionError(what + ": no path avoiding the corners pre-allocated for the other "
                                    "edges" +
                             (rule.internal ? "" : " and the surface corners of the other paths"));
  edge.path.clear();
  if (lowFixed)
    edge.path.push_back(from);
  edge.path.insert(edge.path.end(), inner.begin(), inner.end());
  if (highFixed)
    edge.path.push_back(to);
}

/// The cost of each step of the path under its rule.
std::vector<double> stepWeights(const VoxelMesh &mesh, const PathRule &rule,
                                const std::vector<Index> &path) {
  std::vector<double> weights;
  for (std::size_t i = 1; i < path.size(); ++i)
    weights.push_back(rule.cost(mesh, mesh.cornerFromIndex(path[i - 1]), mesh.cornerFromIndex(path[i])));
  return weights;
}

/// The internal paths (an internal node at one end: its dual region has a
/// child and a parent along every axis) first, then the boundary ones; each
/// group from the shortest to the longest (Euclidean distance between their
/// nodes; ties: first in `edges`).
void traceEdgePaths(const VoxelMesh &mesh, const std::vector<DualInfo> &infos,
                    const DualIndexMap &index, const std::vector<std::array<int, 12>> &boxEdges,
                    std::vector<PrimaryEdge> &edges) {
  auto length = [&](const PrimaryEdge &edge) {
    const Index3 d = infos[index.at(edge.duals[1])].node - infos[index.at(edge.duals[0])].node;
    return d.cast<double>().matrix().norm();
  };
  std::vector<PathRule> rules(edges.size());
  for (std::size_t e = 0; e < edges.size(); ++e) {
    rules[e].internal = splitAxes(infos[index.at(edges[e].duals[0])]) == 7u ||
                        splitAxes(infos[index.at(edges[e].duals[1])]) == 7u;
    rules[e].normals = edgeNormals(edges[e], static_cast<int>(e), boxEdges);
    rules[e].nodes = {infos[index.at(edges[e].duals[0])].node, infos[index.at(edges[e].duals[1])].node};
  }
  std::vector<std::size_t> order(edges.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    if (rules[a].internal != rules[b].internal)
      return rules[a].internal;
    return length(edges[a]) < length(edges[b]);
  });

  Reservations reservations;
  for (std::size_t e = 0; e < edges.size(); ++e)
    for (const bool atLow : {true, false}) {
      const EdgeEnd end = edgeEnd(infos, index, edges[e], atLow);
      if (hasOwnStep(mesh, rules[e], end))
        reservations[mesh.cornerIndex(end.step)].push_back(&edges[e]);
    }
  const std::vector<Directions> directions = nodeDirections(edges, index, infos.size());
  std::unordered_set<Index> taken;
  for (const std::size_t e : order) {
    traceEdgePath(mesh, rules[e], infos, index, taken, reservations, directions, edges[e]);
    edges[e].weights = stepWeights(mesh, rules[e], edges[e].path);
    taken.insert(edges[e].path.begin(), edges[e].path.end());
  }
}

// --- Filling along the nodes and edges ----------------------------------------------

/// Around each node, the voxel in the octant of each box having the node's
/// dual region as a corner goes to that box, whichever dual region it is in.
void fillAroundNodes(const VoxelMesh &mesh, const std::vector<Box> &boxes,
                     const std::vector<DualInfo> &infos, PerVoxel<std::int32_t> &primaryOf) {
  for (BoxIndex b = 0; b < static_cast<BoxIndex>(boxes.size()); ++b)
    for (int corner = 0; corner < 8; ++corner) {
      const Index3 &node = infos[boxes[b][corner]].node;
      const Index3 cell = node - Index3((corner >> 0) & 1, (corner >> 1) & 1, (corner >> 2) & 1);
      const VoxelId v = mesh.voxelAt(cell);
      if (v != EMPTY_VOXEL)
        primaryOf[v] = b;
    }
}

/// Along each edge path, at every step going in the edge's direction (+axis,
/// from the low node to the high one), the 4 voxels around the step's grid
/// edge go to the boxes sharing the edge, by quadrant around it: the pattern
/// of its (up to) 4 primary regions. The other steps fill nothing.
void fillAlongEdges(const VoxelMesh &mesh, const std::vector<PrimaryEdge> &edges,
                    const std::vector<std::array<int, 12>> &boxEdges,
                    PerVoxel<std::int32_t> &primaryOf) {
  for (int e = 0; e < static_cast<int>(edges.size()); ++e) {
    const PrimaryEdge &edge = edges[e];
    const std::array<BoxIndex, 4> boxes = quadrantBoxes(edge, e, boxEdges);
    const int axis = axisIndex(edge.axis);
    const std::array<int, 2> others = otherAxes(axis);
    for (std::size_t i = 1; i < edge.path.size(); ++i) {
      const Index3 from = mesh.cornerFromIndex(edge.path[i - 1]);
      if (((mesh.cornerFromIndex(edge.path[i]) - from) != unitStep(axis)).any())
        continue;
      for (int q = 0; q < 4; ++q) {
        Index3 cell = from;
        cell[others[0]] -= 1 - (q & 1);
        cell[others[1]] -= 1 - ((q >> 1) & 1);
        const VoxelId v = mesh.voxelAt(cell);
        if (v != EMPTY_VOXEL && boxes[q] != noBox)
          primaryOf[v] = boxes[q];
      }
    }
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

/// The unit step towards side `side` (2 * axis + positive).
Index3 sideStep(int side) {
  Index3 step = Index3::Zero();
  step[side / 2] = side % 2 ? 1 : -1;
  return step;
}

/// The voxel of the region behind skin quad q (whose normal points to
/// `side`).
Index3 quadCell(const VoxelMesh &mesh, const MeshRegionBoundaries &skin, QuadMesh::CellId q,
                int side) {
  Index3 low = mesh.cornerFromIndex(skin.pointCorner(skin.cell(q)[0]));
  for (const QuadMesh::PointId p : skin.cell(q))
    low = low.min(mesh.cornerFromIndex(skin.pointCorner(p)));
  return side % 2 ? low - sideStep(side) : low;
}

/// "primary region P: skin patch of N quads at (x, y, z), bordered by edges
/// e (axis), ...: ".
std::string describePatch(const VoxelMesh &mesh, const MeshRegionBoundaries &skin,
                          const QuadMeshAdjacency &adjacency, int primaryIndex,
                          const PrimaryRegion &primary, const std::vector<QuadMesh::CellId> &patch,
                          const std::array<bool, 12> &bordering) {
  static const char *axisNames = "XYZ";
  const auto [p, r] = adjacency.edge(patch.front(), 0);
  std::string text = "primary region " + std::to_string(primaryIndex) + ": skin patch of " +
                     std::to_string(patch.size()) + " quads at " +
                     cornerString(mesh.cornerFromIndex(skin.pointCorner(p))) + ", bordered by edges";
  for (int k = 0; k < 12; ++k)
    if (bordering[k])
      text += std::string(" ") + std::to_string(primary.edges[k]) + " (" +
              axisNames[VoxelMeshCutter::boxEdgeAxis(k)] + ")";
  return text + ": ";
}

/// Splits the skin of `primary` into patches along its edge paths, and gives
/// each patch a box side. A patch whose side cannot be found is left
/// Unlabelled; returns why (empty if every patch got a side).
std::string labelSkinSides(const VoxelMesh &mesh, const PerVoxel<std::int32_t> &primaryOf,
                           const std::vector<PrimaryEdge> &edges, int primaryIndex,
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
  std::vector<int> normalSide(skin.cellCount());
  for (QuadId q = 0; q < static_cast<QuadId>(skin.cellCount()); ++q)
    normalSide[q] = dominantSide(quadNormal(skin, q));
  std::vector<Index3> cellOf(skin.cellCount());
  for (QuadId q = 0; q < static_cast<QuadId>(skin.cellCount()); ++q)
    cellOf[q] = quadCell(mesh, skin, q, normalSide[q]);
  auto inRegion = [&](const Index3 &cell) {
    const VoxelId v = mesh.voxelAt(cell);
    return v != EMPTY_VOXEL && primaryOf[v] == primaryIndex;
  };
  // Quads with opposite normals (same axis, opposite signs) are never joined,
  // nor two sides of one voxel whose diagonal neighbour across their shared
  // edge (one step along each normal) is in the region: they only touch
  // through that edge.
  auto joined = [&](QuadId a, QuadId b) {
    if ((normalSide[a] ^ normalSide[b]) == 1)
      return false;
    if (normalSide[a] / 2 == normalSide[b] / 2 || (cellOf[a] != cellOf[b]).any())
      return true;
    return !inRegion(cellOf[a] + sideStep(normalSide[a]) + sideStep(normalSide[b]));
  };
  Flooder<QuadMeshAdjacency> patchFlooder(adjacency);
  patchFlooder.setNeighbourhood(
      [&](const QuadMeshAdjacency &adj, QuadId q, const std::function<void(QuadId)> &visit) {
        adj.forEachNeighbour(q, [&](QuadId n, PointId p, PointId r) {
          if (boxEdgeAlong(p, r) == -1 && joined(q, n))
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
        error = describePatch(mesh, skin, adjacency, primaryIndex, primary, patch, bordering) +
                e.what();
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

/// sc(v): the number of octants on which O(v) and O(c) agree, 0 to 8.
int similarity(unsigned vertexOctants, unsigned cornerOctants) {
  return 8 - static_cast<int>(std::bitset<8>(vertexOctants ^ cornerOctants).count());
}

/// The corners of the region's voxels, as VoxelMesh::cornerIndex, sorted.
std::set<Index> regionCorners(const VoxelMesh &mesh, const MeshRegion &dual) {
  std::set<Index> corners;
  for (const VoxelId v : dual.voxels())
    for (int c = 0; c < 8; ++c)
      corners.insert(mesh.cornerIndex(mesh.position(v) + VoxelMesh::cubeCornerOffset(c)));
  return corners;
}

/// Whether all 8 cells around the grid corner are voxels of `dual`.
bool insideRegion(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                  const MeshRegion &dual, const Index3 &corner) {
  int inside = 0;
  mesh.forEachVoxelAroundCorner(corner, [&](VoxelId v, int) { inside += dualOf[v] == &dual; });
  return inside == 8;
}

/// C(R): the corners of the region's voxels with the highest similarity to
/// its polycube corner. An internal region (a child and a parent along every
/// axis) does not admit corners on its own boundary.
std::vector<Index3> nodeCandidates(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                                   const MeshRegion &dual, unsigned octants, bool internal) {
  std::vector<Index3> candidates;
  int best = std::numeric_limits<int>::min();
  for (const Index index : regionCorners(mesh, dual)) {
    const Index3 corner = mesh.cornerFromIndex(index);
    if (internal && !insideRegion(mesh, dualOf, dual, corner))
      continue;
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

std::vector<DualIndex> boundaryMembers(const std::vector<DualIndex> &zone,
                                       const std::vector<bool> &internal) {
  std::vector<DualIndex> boundary;
  std::copy_if(zone.begin(), zone.end(), std::back_inserter(boundary),
               [&](DualIndex d) { return !internal[d]; });
  return boundary;
}

double meanNodeCoordinate(const std::vector<DualIndex> &regions, const std::vector<DualInfo> &infos,
                          int axis) {
  double sum = 0.0;
  for (const DualIndex d : regions)
    sum += static_cast<double>(infos[d].node[axis]);
  return sum / static_cast<double>(regions.size());
}

void placeNodes(const VoxelMesh &mesh, const PerVoxel<MeshRegion *> &dualOf,
                const std::vector<MeshRegion *> &duals, const std::vector<Box> &boxes,
                std::vector<DualInfo> &infos) {
  const std::vector<unsigned> octants = filledOctants(boxes, duals.size());
  std::vector<std::vector<Index3>> candidates;
  std::vector<bool> internal(duals.size());
  for (std::size_t d = 0; d < duals.size(); ++d) {
    internal[d] = splitAxes(infos[d]) == 7u;
    candidates.push_back(nodeCandidates(mesh, dualOf, *duals[d], octants[d], internal[d]));
    if (candidates.back().empty())
      throw PrimaryRegionError("internal dual region " + std::to_string(d) +
                               " has no grid corner off its own boundary");
  }

  // m(Z_a) from the zone's boundary regions only (some child or parent
  // missing); a zone of internal regions only takes its bounding box's middle.
  for (int axis = 0; axis < 3; ++axis)
    for (const std::vector<DualIndex> &zone : zones(boxes, duals.size(), axis)) {
      const std::vector<DualIndex> boundary = boundaryMembers(zone, internal);
      const double boxMiddle = zoneBoxMiddle(zone, infos, axis);
      const double middle =
          boundary.empty() ? boxMiddle : zoneMiddle(boundary, candidates, axis, boxMiddle);
      for (const DualIndex d : zone)
        infos[d].target[axis] = middle;
    }
  for (std::size_t d = 0; d < duals.size(); ++d)
    infos[d].node = closestCandidate(mesh, candidates[d], infos[d].target);

  // Then, averagingPasses times, m(Z_a) becomes the mean of the nodes of the
  // zone's boundary regions and each boundary node is chosen again.
  constexpr int averagingPasses = 2;
  for (int pass = 0; pass < averagingPasses; ++pass) {
    for (int axis = 0; axis < 3; ++axis)
      for (const std::vector<DualIndex> &zone : zones(boxes, duals.size(), axis)) {
        const std::vector<DualIndex> boundary = boundaryMembers(zone, internal);
        if (boundary.empty())
          continue;
        const double mean = meanNodeCoordinate(boundary, infos, axis);
        for (const DualIndex d : boundary)
          infos[d].target[axis] = mean;
      }
    for (std::size_t d = 0; d < duals.size(); ++d)
      if (!internal[d])
        infos[d].node = closestCandidate(mesh, candidates[d], infos[d].target);
  }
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
  checkCornersClaimedOnce(boxes, duals.size());

  PrimaryStructure result = noPrimaryRegions();
  for (std::size_t d = 0; d < duals.size(); ++d)
    result.nodes.emplace(duals[d], infos[d].node);
  // What is built is kept even on failure, so that the failed state can be
  // exported (skin patches with no side are Unlabelled).
  std::string skinError;
  try {
    std::vector<std::array<int, 12>> boxEdges;
    result.edges = makeEdges(boxes, duals, boxEdges);
    traceEdgePaths(mesh_, infos, index, boxEdges, result.edges);

    // Each step only fills the voxels the steps before it left.
    fillAroundNodes(mesh_, boxes, infos, result.nodeAndEdgePrimaryOf);
    fillAlongEdges(mesh_, result.edges, boxEdges, result.nodeAndEdgePrimaryOf);
    result.primaryOf = result.nodeAndEdgePrimaryOf;
    assignInterfaces(mesh_, boxes, infos, result.edges, result.primaryOf);
    result.interfacePrimaryOf = result.primaryOf;
    result.unclaimedVoxels = static_cast<std::size_t>(
        std::count(result.primaryOf.begin(), result.primaryOf.end(), noBox));
    floodUnclaimedVoxels(mesh_, result.primaryOf);
    std::vector<std::vector<VoxelId>> boxVoxels =
        voxelsOfBoxes(mesh_, boxes.size(), result.primaryOf);

    result.regions = makePrimaryRegions(mesh_, boxes, duals, boxEdges, boxVoxels);
    for (std::size_t b = 0; b < result.regions.size(); ++b) {
      const std::string error =
          labelSkinSides(mesh_, result.primaryOf, result.edges, static_cast<int>(b), result.regions[b]);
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
  return asField(primary_.nodeAndEdgePrimaryOf);
}

VoxelField<std::int32_t> VoxelMeshCutter::interfacePrimaryRegionField() const {
  return asField(primary_.interfacePrimaryOf);
}

VoxelField<std::int32_t> VoxelMeshCutter::asField(const PerVoxel<std::int32_t> &primaryOf) const {
  VoxelField<std::int32_t> field(mesh_, -1);
  for (VoxelId v = 0; v < mesh_.voxelCount(); ++v)
    field(mesh_.position(v)) = primaryOf[v];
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
