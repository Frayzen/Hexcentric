#ifndef VOXEL_MESH_HPP
#define VOXEL_MESH_HPP

#include "dual_region.hpp"
#include "dual_region_interface.hpp"
#include "graph.hpp"
#include "ids.hpp"
#include "mesh_loader.hpp"
#include "signed_axis.hpp"
#include <Eigen/Dense>
#include <Eigen/Eigen>
#include <cmath>
#include <set>
#include <unsupported/Eigen/CXX11/Tensor>
#include <vector>

struct BBox {
  Vertex min = {INFINITY, INFINITY, INFINITY};
  Vertex max = {-INFINITY, -INFINITY, -INFINITY};

  inline void update(const Vertex &v) {
    for (Axis d = 0; d < DIMENSION; d++) {
      min[d] = std::min(min[d], v[d]);
      max[d] = std::max(max[d], v[d]);
    }
  }
};

enum class CutFlag : uint8_t { TopRegion, BottomRegion, Undefined };

using CutFlagTensor = Eigen::Tensor<CutFlag, 3>;

struct VoxelPath {
  std::vector<Voxel> nodes;
  Axis normal;
};

struct VoxelMesh {
private:
  Voxel findCorner(DualRegion &r);
  std::vector<Voxel> findShortestPath(Voxel start, Voxel end, Axis a);
  std::vector<SliceId>
  computeLayerCandidates(Axis axis, std::vector<DualRegionId> regions);
  Graph voxelGraph;

  Eigen::Vector2i getSliceSize(Axis axis) const;

  Eigen::Vector2i getCoordsInSlice(Axis axis, const Voxel &voxel) const;

public:
  TetrahedralMesh &tetMesh;
  size_t nbVoxel;

  std::array<std::vector<SliceId>, DIMENSION> cutHistory;
  Eigen::Tensor<VoxelId, DIMENSION> voxels;
  Eigen::Tensor<DualRegionId, DIMENSION> voxelToRegion;
  Eigen::Tensor<bool, DIMENSION> voxelBoundaryFlag;
  Eigen::Tensor<bool, DIMENSION> voxelEdgeFlag;
  Eigen::Tensor<Axis, DIMENSION> voxelPathFlag;
  Eigen::Tensor<std::array<IntegerSign, DIMENSION>, DIMENSION> voxelNormals;
  std::vector<Voxel> idToVoxel;

  Eigen::Tensor<Eigen::Vector3<bool>, DIMENSION> voxelToCutVisibility;

  std::vector<DualRegion> regions;

  void buildMesh(size_t amountVoxelMaxSide);
  double voxelSize;
  Vertex origin;
  VoxelMesh(TetrahedralMesh &tetMesh, size_t amountVoxelMaxSide)
      : tetMesh(tetMesh), voxelGraph(0) {
    buildMesh(amountVoxelMaxSide);
  }

  bool isCutAllowed(Axis a, const Voxel &v);
  bool findWay(Axis axis, SliceId sliceId, const DualRegionInterface &first,
               const DualRegionInterface &second);

  // return true if the cut happened correctly
  // it could return false if a cut already happened on this slide for this axis
  void cut(Axis axis, Voxel origin);
  std::vector<Voxel> findCorners();
  std::vector<VoxelPath> findPaths();

  void tetrahedraVoxels(const Vertex &A, const Vertex &B, const Vertex &C,
                        const Vertex &D);
  Voxel bounds() const {
    Voxel res;
    for (Axis d = 0; d < DIMENSION; d++)
      res[d] = voxels.dimension(d);
    return res;
  };

  void updateBoundaryNormals();

  VoxelId getId(const Voxel &v) const;
  Voxel getVoxel(VoxelId id) const;

  std::tuple<CutFlagTensor, std::set<DualRegionId>, std::set<DualRegionId>,
             std::set<DualRegionId>>
  computeCutRegions(Axis axis, Voxel origin);

  std::vector<Voxel>
  getCrossNeighbours(const Voxel &v,
                     std::array<bool, DIMENSION> axisMask = {true, true, true},
                     bool includeNoVoxel = false) const;
  std::vector<Voxel> getCubeNeighbours(const Voxel &v) const;

  void saveDotfile(Axis a, std::string filename);

  Voxel findFurthestFromBoundary() const;

  bool canCut(Voxel &v, Axis cutAxis) const {
    if (v[cutAxis] <= 1 || v[cutAxis] == bounds()[cutAxis] - 1)
      return false;
    for (int i : {-2, -1, 1}) {
      Voxel neighbour = v;
      neighbour[cutAxis] += i;
      if (voxels(neighbour.x(), neighbour.y(), neighbour.z()) == NO_VOXEL)
        return false;
    }

    for (Axis a = 0; a < DIMENSION; a++) {
      if (a == cutAxis)
        continue;
      if (!voxelToCutVisibility(v.x(), v.y(), v.z())[a])
        return false;
    }
    for (SliceId previousCuts : cutHistory[cutAxis]) {
      if (std::abs(v[cutAxis] - previousCuts) < 2)
        return false;
    }
    return true;
  };

  void updateVoxelVisibility(Voxel v, Axis a);
  bool inBounds(Voxel &v) const;
};

#endif
