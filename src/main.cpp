#include "BoundaryDistance.hpp"
#include "CutFinder.hpp"
#include "Export.hpp"
#include "VoxelMeshCutter.hpp"
#include "VoxelMeshLoader.hpp"

#include <algorithm>
#include <exception>
#include <iostream>
#include <string>
#include <vector>

namespace {

struct Arguments {
  std::string meshPath;
  int automaticCuts = 0;
  int minVoxelsPerAxis = 32;
  std::string outputPrefix = "out";
};

void printUsage(const char *program) {
  std::cerr << "Usage: " << program
            << " <tet-mesh.vtk|.vtu> [cuts=0] [minVoxelsPerAxis=32] "
               "[outputPrefix=out]\n"
            << "  cuts: automatic cuts after the first one (along X, Y and Z "
               "through\n"
            << "        the deepest voxel)\n"
            << "Writes <outputPrefix>_*.vtu / .pvd (see Export.hpp)\n";
}

Arguments parseArguments(int argc, char **argv) {
  Arguments args;
  args.meshPath = argv[1];
  if (argc >= 3)
    args.automaticCuts = std::stoi(argv[2]);
  if (argc >= 4)
    args.minVoxelsPerAxis = std::stoi(argv[3]);
  if (argc >= 5)
    args.outputPrefix = argv[4];
  if (args.automaticCuts < 0)
    throw std::invalid_argument("the number of cuts must be >= 0");
  return args;
}

std::string formatCell(const VoxelMesh::Index3 &ijk) {
  return "(" + std::to_string(ijk.x()) + ", " + std::to_string(ijk.y()) + ", " +
         std::to_string(ijk.z()) + ")";
}

void printSummary(VoxelMeshCutter &cutter) {
  if (!cutter.primaryRegionError().empty())
    std::cerr << "Primary regions failed: " << cutter.primaryRegionError() << "\n";
  std::cout << cutter.cutCount() << " cuts, " << cutter.dualRegions().size() << " dual regions, "
            << cutter.primaryRegions().size() << " primary regions, "
            << cutter.primaryEdges().size() << " edges\n";
}

void printQuality(std::size_t primary, const Cubifier &cubifier) {
  const auto &scaled = cubifier.scaledJacobians();
  const double minScaled = scaled.empty() ? 1.0 : *std::min_element(scaled.begin(), scaled.end());
  std::cout << "Primary region " << primary << ": " << cubifier.nodeCount() << " nodes, "
            << cubifier.invertedCount() << " inverted hexahedra, min scaled Jacobian " << minScaled
            << ", " << cubifier.conflicts() << " constraint conflicts\n";
}

/// The parametrization of every primary region; failed regions are reported
/// and left out.
std::vector<Cubifier> cubify(const VoxelMeshCutter &cutter, bool verbose) {
  std::vector<Cubifier> cubifiers;
  for (std::size_t primary = 0; primary < cutter.primaryRegions().size(); ++primary) {
    try {
      cubifiers.emplace_back(cutter, primary);
      if (verbose)
        printQuality(primary, cubifiers.back());
    } catch (const std::exception &e) {
      std::cerr << "Cubifier failed on primary region " << primary << ": " << e.what() << "\n";
    }
  }
  return cubifiers;
}

/// Along X, Y and Z through the deepest voxel, as one valid transaction.
void makeFirstCut(VoxelMeshCutter &cutter) {
  const VoxelId center = deepestVoxel(cutter.mesh());
  std::cout << "First cut through voxel " << formatCell(cutter.mesh().position(center)) << "\n";
  try {
    cutter.cutValid({{center, Axis::X}, {center, Axis::Y}, {center, Axis::Z}});
  } catch (const CutError &e) {
    std::cerr << "First cut rejected: " << e.what() << "\n";
  }
  printSummary(cutter);
}

void printCandidate(int cut, const VoxelMesh &mesh, const CutCandidate &candidate) {
  std::cout << "Cut " << cut << ": cluster of " << candidate.cluster.size()
            << " voxels (heuristic <= " << candidate.threshold << "), center voxel "
            << formatCell(mesh.position(candidate.worst)) << ", node " << formatCell(candidate.node)
            << ", seed "
            << (candidate.seed == EMPTY_VOXEL ? std::string("none (barycenter not on a voxel)")
                                              : formatCell(mesh.position(candidate.seed)))
            << ", uvw "
            << candidate.worstUvw.transpose() << ", cluster uvw "
            << candidate.clusterUvw.transpose() << " -> node uvw " << candidate.nodeUvw.transpose()
            << ", cluster bbox " << candidate.clusterSize.transpose() << ", stretch "
            << candidate.stretch.transpose() << ", reach " << candidate.maxReach.transpose()
            << ", span " << candidate.sumReach.transpose();
}

/// Tries the candidate's axes in order, keeping the first valid cut.
bool cutAlongFirstValidAxis(VoxelMeshCutter &cutter, const CutCandidate &candidate) {
  std::cout << "\n  axes to try:";
  for (const Axis axis : candidate.axes) {
    std::cout << " " << axisName(axis);
    const VoxelId axisSeed = candidate.axisSeeds[axisIndex(axis)];
    if (axisSeed != candidate.seed)
      std::cout << " (at " << formatCell(cutter.mesh().position(axisSeed)) << ", on the surface)";
  }
  for (const Axis axis : allAxes)
    if (std::find(candidate.axes.begin(), candidate.axes.end(), axis) == candidate.axes.end())
      std::cout << " (" << axisName(axis) << ": no allowed voxel found)";
  std::cout << "\n";
  for (const Axis axis : candidate.axes) {
    try {
      cutter.cutValid(candidate.axisSeeds[axisIndex(axis)], axis);
      std::cout << "  " << axisName(axis) << ": cut\n";
      return true;
    } catch (const CutError &e) {
      std::cout << "  " << axisName(axis) << ": REJECTED, " << e.what() << "\n";
    }
  }
  std::cout << "  " << (candidate.axes.empty() ? "no allowed axis" : "no axis worked")
            << ", stopping\n";
  return false;
}

/// Returns false when no cut could be made.
bool makeAutomaticCut(int cut, VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers) {
  const CutCandidate candidate = findCutCandidate(cutter, cubifiers);
  if (candidate.hex < 0) {
    std::cout << "Cut " << cut << ": no candidate, stopping\n";
    return false;
  }
  printCandidate(cut, cutter.mesh(), candidate);
  return cutAlongFirstValidAxis(cutter, candidate);
}

void printWritten(const std::vector<std::string> &files) {
  for (const std::string &file : files)
    std::cout << "Wrote " << file << "\n";
}

void writeOutputs(VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                  const std::string &prefix) {
  const CutCandidate next = findCutCandidate(cutter, cubifiers);
  if (next.hex >= 0)
    printWritten(exportCutCandidate(cutter.mesh(), next, prefix));
  printWritten(exportAll(cutter, prefix));
  printWritten(exportParametric(cubifiers, prefix));
}

} // namespace

int main(int argc, char **argv) {
  if (argc < 2 || argc > 5) {
    printUsage(argv[0]);
    return 1;
  }

  try {
    const Arguments args = parseArguments(argc, argv);
    const VoxelMesh mesh = loadTetMesh(args.meshPath, args.minVoxelsPerAxis);
    std::cout << "Loaded '" << args.meshPath << "': " << mesh.nx() << " x " << mesh.ny() << " x "
              << mesh.nz() << " grid, " << mesh.voxelCount() << " voxels\n";

    VoxelMeshCutter cutter(mesh);
    makeFirstCut(cutter);

    std::vector<Cubifier> cubifiers = cubify(cutter, args.automaticCuts == 0);
    for (int cut = 1; cut <= args.automaticCuts; ++cut) {
      if (!makeAutomaticCut(cut, cutter, cubifiers))
        break;
      printSummary(cutter);
      cubifiers = cubify(cutter, cut == args.automaticCuts);
    }

    writeOutputs(cutter, cubifiers, args.outputPrefix);
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
