
#include "voxel_mesh.hpp"
#include "constants.hpp"
#include "dual_region.hpp"
#include "ids.hpp"
#include "signed_axis.hpp"
#include "utils.hpp"
#include <fstream>

#include <Eigen/Eigen>
#include <unsupported/Eigen/CXX11/Tensor>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <queue>
#include <stdexcept>
#include <unordered_map>
#include <vector>

static const VoxelId INVALID_VOXEL_ID = std::numeric_limits<VoxelId>::max();

VoxelId VoxelMesh::getId(const Voxel &v) const {
  return voxels(v.x(), v.y(), v.z());
}

Voxel VoxelMesh::getVoxel(VoxelId id) const { return idToVoxel[id]; }

void VoxelMesh::tetrahedraVoxels(const Vertex &A, const Vertex &B,
                                 const Vertex &C, const Vertex &D) {
  if (voxelSize <= 0.0)
    throw std::invalid_argument("voxelSize must be positive");

  // Tetrahedron bounding box
  const Vertex tetMin = A.cwiseMin(B).cwiseMin(C).cwiseMin(D);

  const Vertex tetMax = A.cwiseMax(B).cwiseMax(C).cwiseMax(D);

  // Convert bounding box to grid coordinates
  const Voxel gridMin =
      ((tetMin - origin) / voxelSize).array().floor().cast<int>();

  const Voxel gridMax =
      ((tetMax - origin) / voxelSize).array().floor().cast<int>();

  const Voxel dimensions = bounds();

  // Iterate over candidate voxels
  for (int i = std::max(0, gridMin.x());
       i <= std::min(dimensions.x() - 1, gridMax.x()); ++i) {

    for (int j = std::max(0, gridMin.y());
         j <= std::min(dimensions.y() - 1, gridMax.y()); ++j) {

      for (int k = std::max(0, gridMin.z());
           k <= std::min(dimensions.z() - 1, gridMax.z()); ++k) {

        if (voxels(i, j, k) != NO_VOXEL)
          continue;

        // Voxel bounding box
        const Vertex boxMin = origin + voxelSize * Vertex(i, j, k);

        const Vertex boxMax = boxMin + Vertex::Constant(voxelSize);

        // Tetrahedron-box intersection test
        if (tetrahedronBoxIntersection(A, B, C, D, boxMin, boxMax)) {
          voxels(i, j, k) = nbVoxel++;
          idToVoxel.push_back(Voxel(i, j, k));
        }
      }
    }
  }
}

void VoxelMesh::updateBoundaryNormals() {
  std::vector<std::array<DualRegionId, DIMENSION>> parents(
      regions.size(), {NO_DUAL_REGION, NO_DUAL_REGION, NO_DUAL_REGION});
  for (DualRegion &region : regions) {
    for (Axis a = 0; a < DIMENSION; a++)
      for (DualRegionInterface &i : region.children[a])
        parents[i.regionId][a] = region.id;
  }
  for (DualRegion &region : regions) {
    for (Axis a = 0; a < DIMENSION; a++) {
      // update boundary normal
      if (region.children[a].size() == 0)
        region.boundaryNormals[a] = NEGATIVE;
      else if (parents[region.id][a] == NO_DUAL_REGION)
        region.boundaryNormals[a] = POSITIVE;
      else
        region.boundaryNormals[a] = ZERO;
    }
  }
  for (DualRegion &region : regions) {
    region.facesNormals = region.boundaryNormals;
    for (Axis a = 0; a < DIMENSION; a++) {
      if (region.facesNormals[a] == ZERO) {
        Axis curAxis = a;
        do {
          curAxis = (curAxis + 1) % DIMENSION;
          DualRegionId layerParentId = region.id;
          while (parents[layerParentId][a] != NO_DUAL_REGION)
            layerParentId = parents[layerParentId][a];
          region.facesNormals[a] = regions[layerParentId].boundaryNormals[a];
        } while (region.facesNormals[a] == ZERO && curAxis != a);
        if (region.facesNormals[a] == ZERO)
          THROW("Unexpected zero while updating boundary normals")
      }
    }
  }
}

Eigen::Vector2i VoxelMesh::getSliceSize(Axis axis) const {
  Eigen::Vector2i size;
  int j = 0;

  for (int i = 0; i < DIMENSION; ++i) {
    if (i != axis)
      size[j++] = voxels.dimension(i);
  }

  return size;
}

Eigen::Vector2i VoxelMesh::getCoordsInSlice(Axis axis,
                                            const Voxel &voxel) const {
  Eigen::Vector2i coords;
  int j = 0;

  for (int i = 0; i < DIMENSION; ++i) {
    if (i != axis)
      coords[j++] = voxel[i];
  }

  return coords;
}

bool VoxelMesh::inBounds(Voxel &v) const {
  return (v.array() >= 0).all() && (v.array() < bounds().array()).all();
}

void VoxelMesh::updateVoxelVisibility(Voxel v, Axis a) {
  assert(voxels(v.x(), v.y(), v.z()) != NO_VOXEL);
  while (inBounds(v) && voxels(v.x(), v.y(), v.z()) != NO_VOXEL)
    v[a]--;
  v[a]++;
  while (inBounds(v) && voxels(v.x(), v.y(), v.z()) != NO_VOXEL) {
    voxelToCutVisibility(v.x(), v.y(), v.z())[a] = true;
    v[a]++;
  }
}

std::tuple<CutFlagTensor, std::set<DualRegionId>, std::set<DualRegionId>,
           std::set<DualRegionId>>
VoxelMesh::computeCutRegions(Axis axis, Voxel origin) {
  if (axis < 0 || axis > DIMENSION)
    THROW("UNEXPECTED AXIS IN computeCutRegions")

  const Voxel dimensions = bounds();
  const SliceId splittingSlice = origin[axis];

  CutFlagTensor flags(dimensions[0], dimensions[1], dimensions[2]);
  flags.setConstant(CutFlag::Undefined);

  std::set<DualRegionId> encounteredRegions;
  std::set<DualRegionId> topRegionNeighbors;
  std::set<DualRegionId> bottomRegionNeighbors;

  // --------------------------------------------------
  // 1. Find the connected cut using a 2D flood fill.
  // --------------------------------------------------

  FlagMatrix cut(getSliceSize(axis).x(), getSliceSize(axis).y());
  cut.setConstant(false);

  std::queue<Voxel> queue;

  if (voxels(origin.x(), origin.y(), origin.z()) == NO_VOXEL)
    return {flags, encounteredRegions, topRegionNeighbors,
            bottomRegionNeighbors};

  queue.push(origin);

  const Eigen::Vector2i originCoords = getCoordsInSlice(axis, origin);
  cut(originCoords.x(), originCoords.y()) = true;

  while (!queue.empty()) {
    const Voxel voxel = queue.front();
    queue.pop();

    updateVoxelVisibility(voxel, axis);

    for (Axis neighborAxis = 0; neighborAxis < DIMENSION; ++neighborAxis) {
      if (neighborAxis == axis)
        continue;

      for (int direction : {-1, 1}) {
        Voxel neighbor = voxel;
        neighbor[neighborAxis] += direction;

        Voxel neighborBelow = neighbor;
        neighborBelow[axis]--;

        const Eigen::Vector2i coords = getCoordsInSlice(axis, neighbor);

        if (coords.x() < 0 || coords.y() < 0 || coords.x() >= cut.rows() ||
            coords.y() >= cut.cols())
          continue;

        if (cut(coords.x(), coords.y()))
          continue;

        if (voxels(neighbor.x(), neighbor.y(), neighbor.z()) == NO_VOXEL)
          continue;

        if (voxels(neighborBelow.x(), neighborBelow.y(), neighborBelow.z()) ==
            NO_VOXEL)
          continue;

        cut(coords.x(), coords.y()) = true;
        queue.push(neighbor);
      }
    }
  }

  // --------------------------------------------------
  // 2. Flood fill one side of the cut.
  // --------------------------------------------------

  auto floodFill = [&](Voxel seed, CutFlag sideFlag,
                       std::set<DualRegionId> &sideNeighbors) {
    if ((seed.array() < 0).any() || (seed.array() >= dimensions.array()).any())
      return;

    if (voxels(seed.x(), seed.y(), seed.z()) == NO_VOXEL)
      return;

    // Do not overwrite voxels already assigned to the
    // other side. A valid separating cut should prevent
    // the two traversals from overlapping.
    if (flags(seed.x(), seed.y(), seed.z()) != CutFlag::Undefined)
      return;

    Eigen::Tensor<bool, 3> visited(dimensions[0], dimensions[1], dimensions[2]);
    visited.setConstant(false);

    std::queue<Voxel> sideQueue;

    sideQueue.push(seed);
    visited(seed.x(), seed.y(), seed.z()) = true;
    flags(seed.x(), seed.y(), seed.z()) = sideFlag;

    const DualRegionId seedRegion = voxelToRegion(seed.x(), seed.y(), seed.z());

    auto res = encounteredRegions.insert(seedRegion);

    std::array<bool, DIMENSION> mask = {false, false, false};
    mask[axis] = true;

    while (!sideQueue.empty()) {
      const Voxel voxel = sideQueue.front();
      sideQueue.pop();

      const DualRegionId currentRegionId =
          voxelToRegion(voxel.x(), voxel.y(), voxel.z());

      for (Axis neighborAxis = 0; neighborAxis < DIMENSION; ++neighborAxis) {

        for (int direction : {-1, 1}) {
          Voxel neighbor = voxel;
          neighbor[neighborAxis] += direction;

          if ((neighbor.array() < 0).any() ||
              (neighbor.array() >= dimensions.array()).any())
            continue;

          const auto x = neighbor.x();
          const auto y = neighbor.y();
          const auto z = neighbor.z();

          if (visited(x, y, z))
            continue;

          if (voxels(x, y, z) == NO_VOXEL)
            continue;

          // Do not enter voxels already assigned to
          // the opposite side.
          if (flags(x, y, z) != CutFlag::Undefined)
            continue;

          const DualRegionId neighborRegionId = voxelToRegion(x, y, z);

          if (neighborRegionId != currentRegionId) {

            // Do not change region along the splitting axis.
            if (neighborAxis == axis) {
              sideNeighbors.insert(neighborRegionId);
              continue;
            }

            // Do not change region outside the projected cut.
            const Eigen::Vector2i coords = getCoordsInSlice(axis, neighbor);

            const DualRegion &neighborRegion = regions[neighborRegionId];

            SliceId sliceId = origin[axis];

            bool canCross = cut(coords.x(), coords.y());
            canCross &= neighborRegion.startSlices[axis] <= sliceId &&
                        neighborRegion.endSlices[axis] >= sliceId;
            if (!canCross) {
              sideNeighbors.insert(neighborRegionId);
              continue;
            }
          }

          // Do not cross the cut.
          if (neighborAxis == axis) {
            const bool crossingCut = (voxel[axis] < splittingSlice &&
                                      neighbor[axis] >= splittingSlice) ||
                                     (voxel[axis] >= splittingSlice &&
                                      neighbor[axis] < splittingSlice);

            if (crossingCut) {
              const Eigen::Vector2i coords = getCoordsInSlice(axis, voxel);

              if (cut(coords.x(), coords.y()))
                continue;
            }
          }

          visited(x, y, z) = true;
          flags(x, y, z) = sideFlag;

          if (neighborRegionId != NO_DUAL_REGION)
            encounteredRegions.insert(neighborRegionId);

          sideQueue.push(neighbor);
        }
      }
    }
  };

  // --------------------------------------------------
  // 3. Traverse the top and bottom sides independently.
  // --------------------------------------------------

  // Top side: origin and positive axis direction.
  floodFill(origin, CutFlag::TopRegion, topRegionNeighbors);

  // Bottom side: immediately below the splitting slice.
  Voxel bottomOrigin = origin;
  bottomOrigin[axis]--;

  floodFill(bottomOrigin, CutFlag::BottomRegion, bottomRegionNeighbors);

  return {flags, encounteredRegions, topRegionNeighbors, bottomRegionNeighbors};
}

void VoxelMesh::cut(Axis axis, Voxel origin) {
  cutHistory[axis].push_back(origin[axis]);
  std::array<bool, DIMENSION> inverteMask = {false, false, false};
  inverteMask[axis] = true;
  std::array<bool, DIMENSION> mask = {true, true, true};
  mask[axis] = false;

  if (getId(origin) == NO_VOXEL)
    THROW("The cutting is not filled")
  DualRegionId originDualRegionId =
      voxelToRegion(origin.x(), origin.y(), origin.z());
  for (Voxel v : getCrossNeighbours(origin, inverteMask)) {
    if (voxelToRegion(v.x(), v.y(), v.z()) != originDualRegionId)
      THROW("Trying to cut on a cut is not valid")
  }

  SliceId splittingSlice = origin[axis];
  auto [flags, encounteredRegions, topRegionNeighbors, bottomRegionNeighbors] =
      computeCutRegions(axis, origin);
  if (regions.size() > 7) {
    for (Axis a = 0; a < DIMENSION; a++) {
      if (a == axis)
        continue;
      if (!voxelToCutVisibility(origin.x(), origin.y(), origin.z())[a])
        THROW("The cut is invalid because it cannot see axis" +
              std::to_string(a));
    }
    if (encounteredRegions.size() < 4)
      THROW("The cut is invalid because it doesnt cut 2 other plans")
  }
  std::vector<DualRegionId> cutRegionToNewRegion(regions.size(),
                                                 NO_DUAL_REGION);
  for (DualRegionId cutRegionId : encounteredRegions) {
    DualRegion &newRegion = regions.emplace_back(regions.size(), *this);
    DualRegion &cutRegion = regions[cutRegionId];
    cutRegionToNewRegion[cutRegionId] = newRegion.id;
    std::vector<Voxel> cutRegionVoxels;
    std::vector<Voxel> newRegionVoxels;
    for (Voxel v : cutRegion) {
      if (flags(v.x(), v.y(), v.z()) == CutFlag::TopRegion) {
        newRegionVoxels.push_back(v);
        voxelToRegion(v.x(), v.y(), v.z()) = newRegion.id;
      } else {
        if (flags(v.x(), v.y(), v.z()) != CutFlag::BottomRegion) {
          std::cerr << "GOT WEIRD VALUE "
                    << static_cast<int>(flags(v.x(), v.y(), v.z()))
                    << std::endl;
          THROW("Invalid BottomRegion");
        }
        cutRegionVoxels.push_back(v);
      }
    }
    cutRegion.voxels = cutRegionVoxels;
    newRegion.voxels = newRegionVoxels;
    cutRegion.updateBounds();
    newRegion.updateBounds();
  }

  for (DualRegionId cutRegionId : encounteredRegions) {
    DualRegion &newRegion = regions[cutRegionToNewRegion[cutRegionId]];
    DualRegion &cutRegion = regions[cutRegionId];

    newRegion.children[axis] = {
        DualRegionInterface(axis, NEGATIVE, cutRegion.id)};
    for (Axis a = 0; a < DIMENSION; a++) {
      std::vector<DualRegionInterface> newCutRegionChildren;
      for (DualRegionInterface &i : cutRegion.children[a]) {
        bool partOfCutRegions = encounteredRegions.contains(i.regionId);
        bool partOfTopRegions = partOfCutRegions;
        partOfTopRegions |= topRegionNeighbors.contains(i.regionId);
        bool partOfBottomRegions = partOfCutRegions;
        partOfBottomRegions |= bottomRegionNeighbors.contains(i.regionId);
        if (partOfTopRegions) {
          DualRegionInterface &created = newRegion.children[a].emplace_back(i);
          if (cutRegionToNewRegion[created.regionId] != NO_DUAL_REGION)
            created.regionId = cutRegionToNewRegion[i.regionId];
        }
        if (partOfBottomRegions)
          newCutRegionChildren.push_back(i);
      }
      cutRegion.children[a] = newCutRegionChildren;
    }
  }

  for (DualRegionId neighborId : topRegionNeighbors) {
    for (DualRegionInterface *i : regions[neighborId].interfaces()) {
      if (cutRegionToNewRegion[i->regionId] != NO_DUAL_REGION)
        i->regionId = cutRegionToNewRegion[i->regionId];
    }
  }
}

std::vector<Voxel> VoxelMesh::getCubeNeighbours(const Voxel &v) const {
  const Voxel dimensions = bounds();
  std::vector<Voxel> res;
  for (Voxel sign : signedHexOffsets) {
    Voxel neighbor = v;
    neighbor += sign;
    if ((neighbor.array() < 0).any() ||
        (neighbor.array() >= dimensions.array()).any())
      continue;
    if (getId(neighbor) != NO_VOXEL)
      res.push_back(neighbor);
  }
  return res;
}

std::vector<Voxel>
VoxelMesh::getCrossNeighbours(const Voxel &v,
                              std::array<bool, DIMENSION> axisMask,
                              bool includeNoVoxel) const {
  const Voxel dimensions = bounds();
  std::vector<Voxel> res;
  for (Axis a = 0; a < DIMENSION; a++) {
    if (!axisMask[a])
      continue;
    for (int da : {-1, 1}) {
      Voxel neighbor = v;
      neighbor(a) += da;
      if ((neighbor.array() < 0).any() ||
          (neighbor.array() >= dimensions.array()).any())
        continue;
      if (includeNoVoxel || getId(neighbor) != NO_VOXEL)
        res.push_back(neighbor);
    }
  }
  return res;
}

void VoxelMesh::buildMesh(size_t amountVoxelMaxSide) {
  BBox bbox;
  for (const Vertex &v : tetMesh.vertices)
    bbox.update(v);

  origin = bbox.min;

  const Vertex diff = bbox.max - bbox.min;

  voxelSize = diff.maxCoeff() / amountVoxelMaxSide;

  if (voxelSize <= 0.0)
    throw std::runtime_error("Invalid voxel size.");

  const Voxel dimensions = (diff / voxelSize).array().floor().cast<int>() + 1;

  voxels.resize(dimensions.x(), dimensions.y(), dimensions.z());
  voxelToRegion.resize(dimensions.x(), dimensions.y(), dimensions.z());
  voxelBoundaryFlag.resize(dimensions.x(), dimensions.y(), dimensions.z());
  voxelEdgeFlag.resize(dimensions.x(), dimensions.y(), dimensions.z());
  voxelToCutVisibility.resize(dimensions.x(), dimensions.y(), dimensions.z());
  voxelToCutVisibility.setConstant({false, false, false});

  voxelPathFlag.resize(dimensions.x(), dimensions.y(), dimensions.z());
  voxelPathFlag.setConstant(NO_AXIS);
  voxelNormals.resize(dimensions.x(), dimensions.y(), dimensions.z());

  voxels.setConstant(NO_VOXEL);

  nbVoxel = 0;
  idToVoxel.clear();
  for (const TMTetrahedron &tet : tetMesh.tets) {
    const Vertex &v1 = tetMesh.vertices[tet[0]];
    const Vertex &v2 = tetMesh.vertices[tet[1]];
    const Vertex &v3 = tetMesh.vertices[tet[2]];
    const Vertex &v4 = tetMesh.vertices[tet[3]];
    tetrahedraVoxels(v1, v2, v3, v4);
  }

  DualRegion initialRegion(0, *this);
  initialRegion.boundaryNormals = {UNDEFINED, UNDEFINED, UNDEFINED};
  initialRegion.facesNormals = {UNDEFINED, UNDEFINED, UNDEFINED};

  for (Axis d = 0; d < DIMENSION; d++) {
    initialRegion.startSlices[d] = 0;
    initialRegion.endSlices[d] = dimensions[d];
  }

  for (size_t i = 0; i < voxels.dimension(0); i++)
    for (size_t j = 0; j < voxels.dimension(1); j++)
      for (size_t k = 0; k < voxels.dimension(2); k++)
        if (voxels(i, j, k) != NO_VOXEL) {
          initialRegion.voxels.push_back(Voxel(i, j, k));
          voxelToRegion(i, j, k) = 0;
          voxelBoundaryFlag(i, j, k) =
              getCrossNeighbours(Voxel(i, j, k)).size() != 6;
          voxelEdgeFlag(i, j, k) =
              getCrossNeighbours(Voxel(i, j, k)).size() <= 4;
        }

  regions.push_back(initialRegion);
}

Voxel VoxelMesh::findCorner(DualRegion &r) {

  Voxel target = Voxel::Zero();

  int numNormals = 0;

  for (Axis d = 0; d < DIMENSION; d++) {

    if (r.boundaryNormals[d] == UNDEFINED)
      THROW("Unexpected boundary normal in findCorner");

    if (r.boundaryNormals[d] == ZERO) {
      target[d] = (r.startSlices[d] + r.endSlices[d]) / 2;
      continue;
    }

    numNormals++;

    target[d] =
        r.boundaryNormals[d] == POSITIVE ? r.endSlices[d] : r.startSlices[d];
  }

  if (numNormals <= 0)
    THROW("Unexpected numNormals in findCorner");

  const Voxel dimensions = bounds();

  double minDist = std::numeric_limits<double>::max();

  Voxel minVoxel = Voxel::Zero();

  for (Voxel v : r) {
    if (!voxelEdgeFlag(v.x(), v.y(), v.z()))
      continue;
    const double dist = (v - target).norm();
    if (dist < minDist) {
      minVoxel = v;
      minDist = dist;
    }
  }

  return minVoxel;
}

std::vector<Voxel> VoxelMesh::findShortestPath(Voxel start, Voxel end, Axis a) {
  using QueueItem = std::pair<double, VoxelId>;

  std::priority_queue<QueueItem, std::vector<QueueItem>,
                      std::greater<QueueItem>>
      queue;

  std::unordered_map<VoxelId, double> distance;
  std::unordered_map<VoxelId, VoxelId> parent;

  const Voxel dimensions = bounds();

  const Vertex A = start.cast<double>();

  const Vertex B = end.cast<double>();

  const Vertex AB = B - A;

  const double lengthSquared = AB.squaredNorm();

  auto distanceToAB = [&](VoxelId id) {
    const Vertex P = getVoxel(id).cast<double>();

    const double t = lengthSquared > 0.0
                         ? std::clamp((P - A).dot(AB) / lengthSquared, 0.0, 1.0)
                         : 0.0;

    const Vertex projection = A + t * AB;

    return (P - projection).norm();
  };

  VoxelId startId = getId(start);
  VoxelId endId = getId(end);
  distance[startId] = 0.0;
  parent[startId] = startId;

  queue.push({0.0, startId});

  while (!queue.empty()) {

    auto [currentDistance, current] = queue.top();
    queue.pop();

    if (currentDistance > distance[current])
      continue;

    if (current == endId)
      break;
    const Voxel v = getVoxel(current);
    for (const Voxel &neighbor : getCrossNeighbours(v)) {
      if (!voxelBoundaryFlag(neighbor.x(), neighbor.y(), neighbor.z()))
        continue;
      const VoxelId neighborId = getId(neighbor);
      const double nbNeighbour = getCrossNeighbours(neighbor).size();
      const double cost = distanceToAB(neighborId) + nbNeighbour * nbNeighbour;

      const double newDistance = currentDistance + cost;

      if (!distance.contains(neighborId) ||
          newDistance < distance[neighborId]) {

        distance[neighborId] = newDistance;
        parent[neighborId] = current;

        queue.push({newDistance, neighborId});
      }
    }
  }

  if (!distance.contains(endId))
    throw std::runtime_error("No path found");

  std::vector<Voxel> path;

  for (VoxelId vId = endId; vId != startId; vId = parent[vId])
    path.push_back(getVoxel(vId));

  path.push_back(start);

  std::reverse(path.begin(), path.end());

  return path;
}

std::vector<Voxel> VoxelMesh::findCorners() {

  std::vector<Voxel> res;

  for (DualRegion &r : regions)
    res.push_back(findCorner(r));

  return res;
}

std::vector<VoxelPath> VoxelMesh::findPaths() {
  std::vector<Voxel> corners = findCorners();

  std::vector<VoxelPath> res;

  const size_t nbRegion = regions.size();

  for (DualRegionId rId = 0; rId < nbRegion; ++rId) {
    DualRegion &r = regions[rId];

    for (Axis a = 0; a < DIMENSION; ++a) {
      for (const DualRegionInterface &interface : r.children[a]) {

        DualRegionId adjId = interface.regionId;

        VoxelPath path;
        path.normal = interface.normal;
        path.nodes =
            findShortestPath(corners[rId], corners[adjId], interface.normal);
        for (Voxel v : path.nodes)
          voxelPathFlag(v.x(), v.y(), v.z()) = interface.normal;
        res.push_back(std::move(path));
      }
    }
  }

  return res;
}

bool VoxelMesh::isCutAllowed(Axis a, const Voxel &v) {
  DualRegion &r = regions[voxelToRegion(v.x(), v.y(), v.z())];
  for (Axis d = 0; d < DIMENSION; d++) {
    if (d == a)
      continue;
    std::array<bool, DIMENSION> axisMask = {false, false, false};
    axisMask[d] = true;
    if (r.interfaces(axisMask).size() == 0)
      return false;
  }
  return true;
}

void VoxelMesh::saveDotfile(Axis a, std::string filename) {
  if (a < 0 || a >= DIMENSION)
    THROW("Unexpected axis in saveDotfile");

  std::ofstream file(filename);

  if (!file.is_open()) {
    throw std::runtime_error("Could not open DOT file: " + filename);
  }

  file << "digraph RegionGraph {\n";
  file << "  rankdir=TB;\n";
  file << "  node [shape=box, style=rounded];\n\n";

  // Write nodes.
  for (const DualRegion &region : regions) {
    file << "  " << region.id << " [label=\"Region " << region.id << "\"];\n";
  }

  file << "\n";

  // Write edges using child relationships.
  for (const DualRegion &region : regions) {
    for (const DualRegionInterface &child : region.children[a]) {
      file << "  " << region.id << " -> " << child.regionId << ";\n";

      // bool foundParent = false;
      // for (const DualRegionInterface &parent :
      // regions[child.regionId].parents[a]) {
      //   if (parent.regionId == region.id) {
      //     foundParent = true;
      //     break;
      //   }
      // }
      // assert(foundParent);
    }
  }

  file << "}\n";
}

// Voxel VoxelMesh::findFurthestFromBoundary() const {

//   const Eigen::Index nx = voxels.dimension(0);
//   const Eigen::Index ny = voxels.dimension(1);
//   const Eigen::Index nz = voxels.dimension(2);

//   using Index = Eigen::Vector3i;

//   const int INF = std::numeric_limits<int>::max();

//   Eigen::Tensor<int, 3> distance(nx, ny, nz);
//   distance.setConstant(INF);

//   constexpr int di[6] = {-1, 1, 0, 0, 0, 0};
//   constexpr int dj[6] = {0, 0, -1, 1, 0, 0};
//   constexpr int dk[6] = {0, 0, 0, 0, -1, 1};

//   using QueueEntry = std::tuple<int, int, int, int>;
//   std::queue<QueueEntry> queue;

//   // Initialize actual surface voxels.
//   for (Eigen::Index i = 0; i < nx; ++i) {
//     for (Eigen::Index j = 0; j < ny; ++j) {
//       for (Eigen::Index k = 0; k < nz; ++k) {

//         if (voxels(i, j, k) == NO_VOXEL) {
//           continue;
//         }

//         bool boundary = false;

//         for (int n = 0; n < 6; ++n) {

//           const Eigen::Index ni = i + di[n];
//           const Eigen::Index nj = j + dj[n];
//           const Eigen::Index nk = k + dk[n];

//           // Outside the volume counts as empty.
//           if (ni < 0 || nj < 0 || nk < 0 || ni >= nx || nj >= ny || nk >= nz
//           ||
//               voxels(ni, nj, nk) == NO_VOXEL) {

//             boundary = true;
//             break;
//           }
//         }

//         if (boundary) {
//           distance(i, j, k) = 0;

//           queue.emplace(0, static_cast<int>(i), static_cast<int>(j),
//                         static_cast<int>(k));
//         }
//       }
//     }
//   }

//   // Multi-source BFS from the actual surface.
//   while (!queue.empty()) {

//     const auto [d, i, j, k] = queue.front();
//     queue.pop();

//     for (int n = 0; n < 6; ++n) {

//       const int ni = i + di[n];
//       const int nj = j + dj[n];
//       const int nk = k + dk[n];

//       if (ni < 0 || nj < 0 || nk < 0 || ni >= nx || nj >= ny || nk >= nz) {
//         continue;
//       }

//       if (voxels(ni, nj, nk) == NO_VOXEL) {
//         continue;
//       }

//       if (distance(ni, nj, nk) > d + 1) {

//         distance(ni, nj, nk) = d + 1;

//         queue.emplace(d + 1, ni, nj, nk);
//       }
//     }
//   }

//   // Find the voxel furthest from the actual surface.
//   // Find the voxel furthest from the actual surface.
//   int maxDistance = -1;
//   Index result(-1, -1, -1);

//   for (Eigen::Index i = 0; i < nx; ++i) {
//     for (Eigen::Index j = 0; j < ny; ++j) {
//       for (Eigen::Index k = 0; k < nz; ++k) {

//         if (voxels(i, j, k) == NO_VOXEL) {
//           continue;
//         }

//         const int d = distance(i, j, k);

//         if (d > maxDistance) {
//           maxDistance = d;
//           result = Index(static_cast<int>(i), static_cast<int>(j),
//                          static_cast<int>(k));
//         }
//       }
//     }
//   }

//   return result;
// }

Voxel VoxelMesh::findFurthestFromBoundary() const {

  const SliceId nx = voxels.dimension(0);
  const SliceId ny = voxels.dimension(1);
  const SliceId nz = voxels.dimension(2);

  constexpr int dx[6] = {-1, 1, 0, 0, 0, 0};
  constexpr int dy[6] = {0, 0, -1, 1, 0, 0};
  constexpr int dz[6] = {0, 0, 0, 0, -1, 1};

  int maxDistance = -1;
  Voxel result(-1, -1, -1);

  for (int i = 0; i < nx; ++i) {
    for (int j = 0; j < ny; ++j) {
      for (int k = 0; k < nz; ++k) {

        if (voxels(i, j, k) == NO_VOXEL) {
          continue;
        }

        int distances[3] = {0, 0, 0};

        // Find nearest surface along each axis.
        for (int axis = 0; axis < 3; ++axis) {

          int minDist = std::numeric_limits<int>::max();

          for (int dir = 0; dir < 2; ++dir) {

            int dist = 0;

            while (true) {

              ++dist;

              const int ni = i + dist * dx[2 * axis + dir];
              const int nj = j + dist * dy[2 * axis + dir];
              const int nk = k + dist * dz[2 * axis + dir];

              if (ni < 0 || nj < 0 || nk < 0 || ni >= nx || nj >= ny ||
                  nk >= nz || voxels(ni, nj, nk) == NO_VOXEL) {
                break;
              }
            }

            minDist = std::min(minDist, dist);
          }

          distances[axis] = minDist;
        }

        const int totalDistance = distances[0] + distances[1] + distances[2];

        if (totalDistance > maxDistance) {
          maxDistance = totalDistance;
          result = Voxel(i, j, k);
        }
      }
    }
  }

  return result;
}
