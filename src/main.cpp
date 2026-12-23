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
#include <set>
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

/// The grid placed at the origin with unit voxels: physical-space outputs
/// have the grid corners at integer coordinates (cell (i, j, k) spans
/// [i, i + 1] x [j, j + 1] x [k, k + 1]). Every metric is scale-invariant.
VoxelMesh inVoxelUnits(VoxelMesh mesh) {
  mesh.setOrigin(VoxelMesh::Vec3::Zero());
  mesh.setVoxelSize(VoxelMesh::Vec3::Ones());
  return mesh;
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

void printPlan(int step, std::size_t rank, const VoxelMeshCutter &cutter,
               const CutHeuristic &heuristic, const CutPlan &plan) {
  const VoxelMesh &mesh = cutter.mesh();
  std::cout << "Step " << step << ": smoothedHeuristic #" << rank + 1 << " "
            << heuristic.smoothedHeuristic[plan.start] << " at voxel "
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

struct Trial {
  double average = 0.0;
  int addedCuts = 0;
};

/// The average scaled Jacobian (CutPlanner's averageScaledJacobian) the
/// primary regions would have after `cut`, and the cuts added in the middle
/// of dual regions left without neighbour along an axis; the cutter is left
/// unchanged. Throws like VoxelMeshCutter::cutValid if the cut does not work.
Trial tryCut(VoxelMeshCutter &cutter, const VoxelMeshCutter::PlannedCut &cut) {
  Trial trial;
  const int before = cutter.cutCount();
  cutter.tryCuts({cut}, [&] {
    trial.average = averageScaledJacobian(computeCutHeuristic(cutter, cubify(cutter, false)));
    trial.addedCuts = cutter.cutCount() - before - 1;
  });
  return trial;
}

using TriedCuts = std::set<std::pair<VoxelId, int>>;

bool isTried(const TriedCuts &tried, const VoxelMeshCutter::PlannedCut &cut) {
  return tried.count({cut.seed, axisIndex(cut.axis)}) > 0;
}

/// Whether the plan has an allowed cut not tried yet.
bool hasNewCut(const CutPlan &plan, const TriedCuts &tried) {
  return std::any_of(plan.cuts.begin(), plan.cuts.end(), [&](const CutPlan::AxisCut &cut) {
    return cut.allowed && !isTried(tried, cut.halfway);
  });
}

/// Tries each allowed axis cut of the plan (undone after), and returns the
/// one leaving the highest average scaled Jacobian. A cut refused
/// (CutError) is skipped; a cut whose build fails otherwise is skipped too,
/// or, with HEXCENTRIC_STOP_ON_FAILED_CUT, stops the run (`attempt` names it
/// for the failure outputs in fail/). Cuts that did not work go to `tried`.
std::optional<VoxelMeshCutter::PlannedCut> bestCut(VoxelMeshCutter &cutter, const CutPlan &plan,
                                                   TriedCuts &tried, Attempt &attempt) {
  std::optional<VoxelMeshCutter::PlannedCut> best;
  double bestAverage = 0.0;
  for (const CutPlan::AxisCut &axisCut : plan.cuts) {
    const VoxelMeshCutter::PlannedCut &cut = axisCut.halfway;
    std::cout << "  along " << axisName(cut.axis) << ": furthest boundary on the "
              << (axisCut.direction > 0 ? "+" : "-") << " side, " << axisCut.reach
              << " voxels away; cut after voxel " << formatCell(cutter.mesh().position(cut.seed))
              << ": ";
    if (!axisCut.allowed) {
      std::cout << "NOT ALLOWED, " << cutter.cutRefusal(cut.seed, cut.axis) << "\n";
      continue;
    }
    if (isTried(tried, cut)) {
      std::cout << "already failed\n";
      continue;
    }
    attempt = {cut};
    try {
      const auto [average, addedCuts] = tryCut(cutter, cut);
      std::cout << "average scaled Jacobian " << average;
      if (addedCuts > 0)
        std::cout << " (" << addedCuts << " middle cut(s) added)";
      std::cout << "\n";
      if (!std::isnan(average) && (!best || average > bestAverage)) {
        best = cut;
        bestAverage = average;
      }
      continue;
    } catch (const CutError &e) {
      std::cout << "REJECTED, " << e.what() << "\n";
    } catch (const std::exception &e) {
#ifdef HEXCENTRIC_STOP_ON_FAILED_CUT
      throw;
#else
      std::cout << "INVALID, " << e.what() << "\n";
#endif
    }
    tried.insert({cut.seed, axisIndex(cut.axis)});
  }
  return best;
}

/// The voxels by increasing smoothedHeuristic, kept to the dual region of the
/// lowest one.
std::vector<VoxelId> startsInLowestDual(const VoxelMeshCutter &cutter,
                                        const CutHeuristic &heuristic) {
  std::vector<VoxelId> starts = voxelsByHeuristic(heuristic);
  if (starts.empty())
    return starts;
  const MeshRegion *dual = &cutter.dualRegionOf(starts.front());
  starts.erase(std::remove_if(starts.begin(), starts.end(),
                              [&](VoxelId v) { return &cutter.dualRegionOf(v) != dual; }),
               starts.end());
  return starts;
}

/// Plans and makes the next cut, validated: clusters are grown from the
/// voxels of the lowest smoothedHeuristic's dual region, by increasing
/// smoothedHeuristic, until one allows a cut. Returns false when none does.
bool makeAutomaticStep(int step, VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                       Attempt &attempt) {
  const CutHeuristic heuristic = computeCutHeuristic(cutter, cubifiers);
  const std::vector<VoxelId> starts = startsInLowestDual(cutter, heuristic);
  if (starts.empty()) {
    std::cout << "Step " << step << ": no heuristic, stopping\n";
    return false;
  }
  TriedCuts tried;
  for (std::size_t rank = 0; rank < starts.size(); ++rank) {
    const CutPlan plan = planCutFrom(cutter, heuristic, starts[rank]);
    if (!hasNewCut(plan, tried))
      continue; // no second dual region, no allowed cut, or only failed ones
    printPlan(step, rank, cutter, heuristic, plan);
    if (const auto best = bestCut(cutter, plan, tried, attempt)) {
      std::cout << "  keeping the cut along " << axisName(best->axis) << " after voxel "
                << formatCell(cutter.mesh().position(best->seed)) << "\n";
      attempt = {*best};
      cutter.cutValid(best->seed, best->axis);
      return true;
    }
  }
  std::cout << "Step " << step << ": no cluster of the dual region allows a cut, stopping\n";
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

void printAttempt(const VoxelMesh &mesh, const Attempt &attempt) {
  std::cerr << "While trying the cut(s):";
  for (const VoxelMeshCutter::PlannedCut &cut : attempt)
    std::cerr << " " << axisName(cut.axis) << " after voxel " << formatCell(mesh.position(cut.seed));
  std::cerr << "\n";
}

/// After an error: the outputs of the last valid state (the failing cut was
/// undone), then, under fail/, the state with the failing cut(s) applied
/// anyway: duals, cuts, and whatever of the primary regions, nodes, edges and
/// skins was built before the failure (skin patches with no side have side
/// -1). No parametric output there.
void writeFailureOutputs(VoxelMeshCutter &cutter, const std::vector<Cubifier> &cubifiers,
                         const Attempt &failed, const std::string &prefix) {
  tryExport("last valid state", [&] {
    writeOutputs(cutter, cubifiers, prefix);
    return std::vector<std::string>{};
  });
  if (!failed.empty())
    printAttempt(cutter.mesh(), failed);
  for (const VoxelMeshCutter::PlannedCut &planned : failed) {
    try {
      cutter.cut(planned.seed, planned.axis);
    } catch (const std::exception &e) {
      std::cerr << "Failed state: " << e.what() << "\n";
    }
  }
  printSummary(cutter);
  tryExport("failed state", [&] { return exportAll(cutter, failPrefix(prefix)); });
}

} // namespace

int main(int argc, char **argv) {
  if (argc < 2 || argc > 5) {
    printUsage(argv[0]);
    return 1;
  }

  try {
    const Arguments args = parseArguments(argc, argv);
    const VoxelMesh mesh = inVoxelUnits(loadTetMesh(args.meshPath, args.minVoxelsPerAxis));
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
    } catch (const std::exception &e) {
      std::cerr << "Error: " << e.what() << "\n";
      writeFailureOutputs(cutter, cubifiers, attempt, args.outputPrefix);
      return 1;
    }

    writeOutputs(cutter, cubifiers, args.outputPrefix);
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
