#include "BoundaryDistance.hpp"
#include "CutPlanner.hpp"
#include "Export.hpp"
#include "VoxelMeshCutter.hpp"
#include "VoxelMeshLoader.hpp"

#include <algorithm>
#include <cmath>
#include <exception>
#include <filesystem>
#include <iostream>
#include <optional>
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
            << "  cuts: automatic steps after the first cut (along X, Y and Z through\n"
            << "        the center of the largest filled box); each step cuts near the\n"
            << "        cluster of lowest heuristic, along the axis that\n"
            << "        leaves the highest average scaled Jacobian\n"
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

using Attempt = std::vector<VoxelMeshCutter::PlannedCut>;

/// Along X, Y and Z through the center of the largest filled box, as one
/// valid transaction. `attempt` is set to the cuts tried.
void makeFirstCut(VoxelMeshCutter &cutter, Attempt &attempt) {
  const VoxelMesh &mesh = cutter.mesh();
  const CellBox box = largestFilledBox(mesh);
  const VoxelId center = largestBoxCenter(mesh);
  std::cout << "Largest filled box: cells " << formatCell(box.lo) << " to " << formatCell(box.hi)
            << " (" << box.volume() << " voxels)\n"
            << "First cut through voxel " << formatCell(mesh.position(center)) << "\n";
  attempt = {{center, Axis::X}, {center, Axis::Y}, {center, Axis::Z}};
  try {
    cutter.cutValid(attempt);
  } catch (const CutError &e) {
    std::cerr << "First cut rejected: " << e.what() << "\n";
  }
  printSummary(cutter);
}

void printPlan(int step, const VoxelMeshCutter &cutter, const CutHeuristic &heuristic,
               const CutPlan &plan) {
  const VoxelMesh &mesh = cutter.mesh();
  std::cout << "Step " << step << ": lowest cutHeuristic "
            << heuristic.cutHeuristic[plan.start] << " at voxel "
            << formatCell(mesh.position(plan.start)) << " (primary region " << plan.primary
            << "), cluster of " << plan.cluster.size() << " / " << plan.regionVoxels
            << " voxels, bbox " << formatCell(plan.lo) << " to " << formatCell(plan.hi)
            << ", barycenter " << plan.barycenter.transpose() << "\n";
  if (plan.otherDual) {
    std::cout << "  reached a second dual region, separated along "
              << axisName(plan.separatingAxis) << "; A = " << plan.projection.transpose()
              << "; axes to try:";
    for (const Axis axis : plan.axes)
      std::cout << " " << axisName(axis);
    std::cout << "\n";
  }
}

/// The average scaled Jacobian (CutPlanner's averageScaledJacobian) the
/// primary regions would have after `cut`; the cutter is left unchanged.
/// Throws like VoxelMeshCutter::cutValid if the cut does not work.
double averageScaledJacobianAfter(VoxelMeshCutter &cutter, const VoxelMeshCutter::PlannedCut &cut) {
  double average = 0.0;
  cutter.tryCuts({cut}, [&] {
    average = averageScaledJacobian(computeCutHeuristic(cutter, cubify(cutter, false)));
  });
  return average;
}

/// Plans and makes the next cut, validated. Returns false when no cut could
/// be made.
bool makeAutomaticStep(int step, VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                       Attempt &attempt) {
  const CutHeuristic heuristic = computeCutHeuristic(cutter, cubifiers);
  const CutPlan plan = planNextCut(cutter, heuristic);
  if (plan.start == EMPTY_VOXEL) {
    std::cout << "Step " << step << ": no heuristic, stopping\n";
    return false;
  }
  printPlan(step, cutter, heuristic, plan);
  if (plan.cuts.empty()) {
    std::cout << "  the cluster reached no second dual region, or no axis has a link to cut: "
                 "stopping\n";
    return false;
  }
  // Each axis is tried and undone; the one leaving the highest average scaled
  // Jacobian is kept. `attempt` is the cut being tried, for the failure
  // outputs. If none works and some failed for want of primary regions, that
  // error stops the run, with `attempt` set to its cut.
  std::optional<NoPrimaryRegionError> noPrimary;
  Attempt noPrimaryAttempt;
  std::optional<VoxelMeshCutter::PlannedCut> best;
  double bestAverage = 0.0;
  for (const CutPlan::AxisCut &axisCut : plan.cuts) {
    const VoxelMeshCutter::PlannedCut &cut = axisCut.halfway;
    std::cout << "  along " << axisName(cut.axis) << ": furthest boundary on the "
              << (axisCut.direction > 0 ? "+" : "-") << " side, " << axisCut.reach
              << " voxels away; cut after voxel " << formatCell(cutter.mesh().position(cut.seed))
              << ": ";
    if (!axisCut.allowed) {
      std::cout << "NOT ALLOWED, the seed does not see a cut along every other axis\n";
      continue;
    }
    attempt = {cut};
    try {
      const double average = averageScaledJacobianAfter(cutter, cut);
      std::cout << "average scaled Jacobian " << average << "\n";
      if (!std::isnan(average) && (!best || average > bestAverage)) {
        best = cut;
        bestAverage = average;
      }
    } catch (const CutError &e) {
      std::cout << "REJECTED, " << e.what() << "\n";
    } catch (const NoPrimaryRegionError &e) {
      std::cout << "REJECTED, " << e.what() << "\n";
      if (!noPrimary) {
        noPrimary = e;
        noPrimaryAttempt = {cut};
      }
    }
  }
  if (best) {
    std::cout << "  keeping the cut along " << axisName(best->axis) << " after voxel "
              << formatCell(cutter.mesh().position(best->seed)) << "\n";
    attempt = {*best};
    cutter.cutValid(best->seed, best->axis);
    return true;
  }
  if (noPrimary) {
    attempt = noPrimaryAttempt;
    throw *noPrimary;
  }
  std::cout << "  no axis worked, stopping\n";
  return false;
}

void printWritten(const std::vector<std::string> &files) {
  for (const std::string &file : files)
    std::cout << "Wrote " << file << "\n";
}

void writeOutputs(VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                  const std::string &prefix) {
  const CutHeuristic heuristic = computeCutHeuristic(cutter, cubifiers);
  std::cout << "AVERAGE SCALED JACOBIAN : " << averageScaledJacobian(heuristic) << "\n";
  printWritten(exportCutPlan(cutter.mesh(), heuristic, planNextCut(cutter, heuristic), prefix));
  printWritten(exportAll(cutter, prefix));
  printWritten(exportParametric(cubifiers, heuristic, prefix));
}

/// `prefix` in a fail/ directory next to it, created: out/run -> out/fail/run.
std::string failPrefix(const std::string &prefix) {
  const std::filesystem::path path(prefix);
  const std::filesystem::path directory = path.parent_path() / "fail";
  std::filesystem::create_directories(directory);
  return (directory / path.filename()).string();
}

/// Runs one export of a failed run; its own failure is reported, not thrown,
/// so that the others are still written.
template <typename Export> void tryExport(const char *what, Export &&write) {
  try {
    printWritten(write());
  } catch (const std::exception &e) {
    std::cerr << "Could not write the " << what << ": " << e.what() << "\n";
  }
}

/// After a NoPrimaryRegionError: the outputs of the last valid state (which
/// cutValid restored), then, under fail/, the dual structure with the failing
/// cuts applied anyway (no primary regions, so no parametric output).
void writeFailureOutputs(VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                         const Attempt &failed, const std::string &prefix) {
  writeOutputs(cutter, cubifiers, prefix);
  for (const VoxelMeshCutter::PlannedCut &planned : failed) {
    try {
      cutter.cut(planned.seed, planned.axis);
    } catch (const CutError &e) {
      std::cerr << "Failed state: " << e.what() << "\n";
    }
  }
  printSummary(cutter);
  tryExport("failed state", [&] { return exportAll(cutter, failPrefix(prefix)); });
}

/// After any other error: the state as it is, under fail/, as far as it can
/// be written.
void writeStateAsIs(VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                    const Attempt &attempt, const std::string &prefix) {
  if (!attempt.empty()) {
    std::cerr << "While trying the cut(s):";
    for (const VoxelMeshCutter::PlannedCut &cut : attempt)
      std::cerr << " " << axisName(cut.axis) << " after voxel "
                << formatCell(cutter.mesh().position(cut.seed));
    std::cerr << "\n";
  }
  const std::string failed = failPrefix(prefix);
  tryExport("dual and primary regions", [&] { return exportAll(cutter, failed); });
  tryExport("next cut", [&] {
    const CutHeuristic heuristic = computeCutHeuristic(cutter, cubifiers);
    return exportCutPlan(cutter.mesh(), heuristic, planNextCut(cutter, heuristic), failed);
  });
  tryExport("parametric space", [&] {
    return exportParametric(cubifiers, computeCutHeuristic(cutter, cubifiers), failed);
  });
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
    std::vector<Cubifier> cubifiers;
    Attempt attempt;
    try {
      makeFirstCut(cutter, attempt);
      cubifiers = cubify(cutter, args.automaticCuts == 0);
      for (int step = 1; step <= args.automaticCuts; ++step) {
        if (!makeAutomaticStep(step, cutter, cubifiers, attempt))
          break;
        printSummary(cutter);
        cubifiers = cubify(cutter, step == args.automaticCuts);
      }
    } catch (const NoPrimaryRegionError &e) {
      std::cerr << "Error: " << e.what() << "\n";
      writeFailureOutputs(cutter, cubifiers, attempt, args.outputPrefix);
      return 1;
    } catch (const std::exception &e) {
      std::cerr << "Error: " << e.what() << "\n";
      writeStateAsIs(cutter, cubifiers, attempt, args.outputPrefix);
      return 1;
    }

    writeOutputs(cutter, cubifiers, args.outputPrefix);
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
