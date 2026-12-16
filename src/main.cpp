#include "BoundaryDistance.hpp"
#include "CutFinder.hpp"
#include "Export.hpp"
#include "PolylineExporter.hpp"
#include "VoxelMeshCutter.hpp"
#include "VoxelMeshLoader.hpp"

#include <algorithm>
#include <exception>
#include <iostream>
#include <string>
#include <vector>

namespace {

std::string cellString(const VoxelMesh &mesh, VoxelId v) {
  const VoxelMesh::Index3 &ijk = mesh.position(v);
  return "(" + std::to_string(ijk.x()) + ", " + std::to_string(ijk.y()) + ", " +
         std::to_string(ijk.z()) + ")";
}

void printSummary(VoxelMeshCutter &cutter) {
  // Each cut updates the primary regions; report if the last update failed.
  if (!cutter.primaryRegionError().empty())
    std::cerr << "Primary regions failed: " << cutter.primaryRegionError()
              << "\n";
  std::cout << cutter.cutCount() << " cuts, " << cutter.dualRegions().size()
            << " dual regions, " << cutter.primaryRegions().size()
            << " primary regions, " << cutter.primaryEdges().size()
            << " edges\n";
}

/// Parametric space of each primary region. A failed region is reported and
/// left out; the others are kept.
std::vector<Cubifier> cubify(const VoxelMeshCutter &cutter, bool verbose) {
  std::vector<Cubifier> cubifiers;
  for (std::size_t p = 0; p < cutter.primaryRegions().size(); ++p) {
    try {
      cubifiers.emplace_back(cutter, p);
      if (!verbose)
        continue;
      const Cubifier &c = cubifiers.back();
      const double minScaled =
          c.scaledJacobians().empty()
              ? 1.0
              : *std::min_element(c.scaledJacobians().begin(),
                                  c.scaledJacobians().end());
      std::cout << "Primary region " << p << ": " << c.nodeCount() << " nodes, "
                << c.invertedCount()
                << " inverted hexahedra, min scaled Jacobian " << minScaled
                << ", " << c.conflicts() << " constraint conflicts\n";
    } catch (const std::exception &e) {
      std::cerr << "Cubifier failed on primary region " << p << ": " << e.what()
                << "\n";
    }
  }
  return cubifiers;
}

} // namespace

int main(int argc, char **argv) {
  if (argc < 2 || argc > 5) {
    std::cerr << "Usage: " << argv[0]
              << " <tet-mesh.vtk|.vtu> [cuts=0] [minVoxelsPerAxis=32] "
                 "[outputPrefix=out]\n"
              << "  cuts: automatic cuts after the first one (along X, Y and Z "
                 "through\n"
              << "        the deepest voxel)\n"
              << "Writes <outputPrefix>_*.vtu / .pvd (see Export.hpp)\n";
    return 1;
  }

  try {
    const std::string path = argv[1];
    const int autoCuts = argc >= 3 ? std::stoi(argv[2]) : 0;
    const int minVoxels = argc >= 4 ? std::stoi(argv[3]) : 32;
    const std::string prefix = argc >= 5 ? argv[4] : "out";
    if (autoCuts < 0)
      throw std::invalid_argument("the number of cuts must be >= 0");

    const VoxelMesh mesh = loadTetMesh(path, minVoxels);
    std::cout << "Loaded '" << path << "': " << mesh.nx() << " x " << mesh.ny()
              << " x " << mesh.nz() << " grid, " << mesh.voxelCount()
              << " voxels\n";

    VoxelMeshCutter cutter(mesh);

    // First cut: along each axis, through the deepest voxel (largest sum
    // over the axes of the distance to the nearest boundary). Only a valid
    // dual structure is accepted: the 3 cuts are applied together, or not
    // at all.
    const VoxelId center = deepestVoxel(mesh);
    std::cout << "First cut through voxel " << cellString(mesh, center) << "\n";
    try {
      cutter.cutValid(
          {{center, Axis::X}, {center, Axis::Y}, {center, Axis::Z}});
    } catch (const std::exception &e) {
      std::cerr << "First cut rejected: " << e.what() << "\n";
    }
    printSummary(cutter);

    // Automatic cuts: aimed at the center of the largest cluster of low
    // heuristic values over all primary regions, along the axis
    // separating it from its dual node best.
    std::vector<Cubifier> cubifiers = cubify(cutter, autoCuts == 0);
    for (int i = 0; i < autoCuts; ++i) {
      const CutCandidate next = findCutCandidate(cutter, cubifiers);
      if (next.hex < 0) {
        std::cout << "Cut " << i + 1 << ": no candidate, stopping\n";
        break;
      }
      std::cout << "Cut " << i + 1 << ": cluster of " << next.cluster.size()
                << " voxels (heuristic <= " << next.threshold
                << "), center voxel " << cellString(mesh, next.worst)
                << ", node (" << next.node.x() << ", " << next.node.y() << ", "
                << next.node.z() << "), seed " << cellString(mesh, next.seed);

      bool done = false;
      for (const Axis a : next.axes) {
        try {
          cutter.cutValid(next.seed, a); // undone if the result is invalid
          std::cout << ", along " << "XYZ"[static_cast<int>(a)] << "\n";
          done = true;
          break;
        } catch (const CutError &e) {
          std::cout << "\n  " << "XYZ"[static_cast<int>(a)]
                    << " failed: " << e.what();
        }
      }
      if (!done) {
        std::cout << (next.axes.empty() ? ": no allowed axis"
                                        : "\n  no axis worked")
                  << ", stopping\n";
        break;
      }
      printSummary(cutter);
      cubifiers = cubify(cutter, i + 1 == autoCuts);
    }

    // Where the next cut would go: cluster center voxel (role 0), dual
    // node (1), seed voxel (2), barycenter (3), cluster voxels (4).
    const CutCandidate next = findCutCandidate(cutter, cubifiers, 0.05);
    if (next.hex >= 0) {
      std::vector<Eigen::Vector3d> points{
          mesh.voxelCenter(next.worst), mesh.cornerPosition(next.node),
          mesh.voxelCenter(next.seed), next.barycenter};
      std::vector<std::int32_t> roles{0, 1, 2, 3};
      for (const VoxelId v : next.cluster) {
        points.push_back(mesh.voxelCenter(v));
        roles.push_back(4);
      }
      writePoints(points, prefix + "_next_cut.vtu", {CellField("role", roles)});
      std::cout << "Wrote " << prefix << "_next_cut.vtu\n";
    }

    for (const std::string &file : exportAll(cutter, prefix))
      std::cout << "Wrote " << file << "\n";
    for (const std::string &file : exportParametric(cubifiers, prefix))
      std::cout << "Wrote " << file << "\n";
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
