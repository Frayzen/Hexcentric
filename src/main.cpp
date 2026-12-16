#include "cubifier.hpp"
#include "dual_saver.hpp"
#include "ids.hpp"
#include "mesh_loader.hpp"
#include "primal_region.hpp"
#include "signed_axis.hpp"
#include "surface_mesh.hpp"
#include "voxel_mesh.hpp"
#include "voxel_mesh_saver.hpp"
#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>

#include <Eigen/Eigen>
#include <Eigen/Eigenvalues>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

#include <fstream>
#include <string>
#include <vector>

void exportPVD(const std::string &filename,
               const std::vector<std::string> &vtuFiles) {
  std::ofstream pvd(filename);

  pvd << "<?xml version=\"1.0\"?>\n";
  pvd << "<VTKFile type=\"Collection\" version=\"0.1\" "
         "byte_order=\"LittleEndian\">\n";
  pvd << "  <Collection>\n";

  for (size_t i = 0; i < vtuFiles.size(); ++i) {
    pvd << "    <DataSet timestep=\"0\" group=\"\" part=\"" << i << "\" file=\""
        << vtuFiles[i] << "\"/>\n";
  }

  pvd << "  </Collection>\n";
  pvd << "</VTKFile>\n";
}

int main(int argc, char *argv[]) {
  if (argc != 2) {
    std::cerr << "Usage: " << argv[0] << " <mesh-file.vtu|mesh-file.vtk>\n";
    return EXIT_FAILURE;
  }
  TetrahedralMesh tetMesh;
  if (!loadTetrahedralMesh(argv[1], tetMesh)) {
    return EXIT_FAILURE;
  }
  std::cout << "READ MESH" << std::endl;
  VoxelMesh mesh(tetMesh, 32);
  mesh.voxelSize = 1;
  mesh.origin = Vertex(0, 0, 0);
  std::cout << "FINISH MESH" << std::endl;

  std::vector<Voxel> junctions;
  std::vector<PrimalRegion> primalRegions;
  try {

// #define COMPUTEJUNCTIONS
#ifdef COMPUTEJUNCTIONS
    // #include "junctions.hpp"
    SurfacePatches patches = buildSurfacePatches(tetMesh);
    std::vector<size_t> patchIds(tetMesh.nbBoundaryFace);
    std::fill(patchIds.begin(), patchIds.end(), 0);
    size_t curPatch = 0;
    for (auto patch : patches.patches) {
      for (FaceId f : patch) {
        patchIds[f] = curPatch;
        assert(f < tetMesh.nbBoundaryFace);
      }
      curPatch++;
    }

    junctions = computeMedialAxisJunctions(mesh, patches);
    std::cout << "FOUND " << junctions.size() << " JUNCTIONS " << std::endl;

    MeshSaver tetMeshSaver(tetMesh, "patches.vtu");
    tetMeshSaver.addField<ElementType::FaceBoundaryType>("patchIds", patchIds);
    tetMeshSaver.saveMesh();
    tetMeshSaver.saveFaces();
#endif

    Voxel furthest = mesh.findFurthestFromBoundary();
    std::cout << "FOUND FURTHEST " << furthest.transpose() << std::endl;
    for (Axis d = 0; d < 3; d++) {
      mesh.cut(d, furthest);
    }

    // B6
    // Voxel mid = mesh.bounds() / 3;
    // for (Axis d = 0; d < DIMENSION; d++) {
    //   assert(mesh.cut(d, mid));
    // }
    // mid.y() *= 2;
    // mid.z() *= 2;
    // for (Axis d = 1; d < DIMENSION; d++) {
    //   mesh.cut(d, mid);
    // }
    // Voxel t(mesh.bounds().x() - 8, 5, 5);
    // mesh.cut(0, t);

    // B0
    // Voxel mid = mesh.bounds() / 2;
    // for (Axis d = 0; d < DIMENSION; d++) {
    //   mesh.cut(d, mid);
    // }

#define ADD_CUTS
#ifdef ADD_CUTS
    const size_t maxCut = 2;

    for (int cutId = 0; cutId < maxCut; cutId++) {
      mesh.updateBoundaryNormals();
      primalRegions = buildPrimalRegions(mesh);
      double worstHexValue = INFINITY;
      Voxel worstHex;
      PrimalRegionId worstHexPrId;
      Axis cutAxis;
      for (PrimalRegion &pr : primalRegions) {
        double prVolume = (pr.endVoxel - pr.startVoxel).prod();
        SurfaceMesh surfaceMesh(pr);
        Cubifier cubifier(surfaceMesh);
        cubifier.computeHeuristics();
        for (size_t i = 0; i < cubifier.hexToVoxel.size(); i++) {
          Voxel voxelCandidate = cubifier.hexToVoxel[i];
          if (mesh.getCrossNeighbours(voxelCandidate).size() != NB_FACE_PER_HEX)
            continue;
          double hexValue = cubifier.hexToValue[i];
          if (hexValue >= worstHexValue)
            continue;
          worstHexValue = hexValue;
          worstHex = voxelCandidate;
          worstHexPrId = pr.id;
          cutAxis = cubifier.hexToAxis[i];
          // std::cout << "FOUND " << i << " FROM " << pr.id << " WITH VALUE "
          // << worstHexValue << std::endl;
        }
      }
      std::cout << "GOT WORST VALUE " << worstHexValue << " AT "
                << worstHex.transpose() << std::endl;
      assert(worstHexValue != INFINITY);
      DualRegionId dualRegionId =
          mesh.voxelToRegion(worstHex.x(), worstHex.y(), worstHex.z());
      DualRegion &dualRegion = mesh.regions[dualRegionId];

      Voxel targetStart = (dualRegion.startSlices + worstHex) / 2;
      Voxel targetEnd = (dualRegion.endSlices + worstHex) / 2;
      Voxel cutVoxelStart = Voxel(-1, -1, -1);
      Voxel cutVoxelEnd = Voxel(-1, -1, -1);
      double minDistanceStart = INFINITY;
      double minDistanceEnd = INFINITY;

      for (Voxel v : primalRegions[worstHexPrId].voxels) {
        if (!mesh.canCut(v, cutAxis))
          continue;
        double distStart = (v - targetStart).cast<double>().norm();
        double distEnd = (v - targetEnd).cast<double>().norm();
        if (distStart < minDistanceStart) {
          minDistanceStart = distStart;
          cutVoxelStart = v;
        }
        if (distEnd < minDistanceEnd) {
          minDistanceEnd = distEnd;
          cutVoxelEnd = v;
        }
      }
      assert(minDistanceEnd != INFINITY);
      assert(minDistanceStart != INFINITY);

      auto [unused0, encounteredRegionsStart, unused1, unused2] =
          mesh.computeCutRegions(cutAxis, cutVoxelStart);
      auto [_unused0, encounteredRegionsEnd, _unused1, _unused2] =
          mesh.computeCutRegions(cutAxis, cutVoxelEnd);
      Voxel cutVoxel;
      std::cout << "GOT ENCOUNTERED" << std::endl;
      std::cout << "START" << encounteredRegionsStart.size() << std::endl;
      std::cout << "END" << encounteredRegionsEnd.size() << std::endl;
      if (encounteredRegionsEnd.size() > encounteredRegionsStart.size())
        cutVoxel = cutVoxelStart;
      else if (encounteredRegionsStart.size() > encounteredRegionsEnd.size())
        cutVoxel = cutVoxelEnd;
      else
        cutVoxel = (cutVoxelStart - worstHex).cast<double>().norm() <
                           (cutVoxelEnd - worstHex).cast<double>().norm()
                       ? cutVoxelEnd
                       : cutVoxelStart;

      std::cout << "CUTTING " << cutAxis << " AT " << cutVoxel.transpose()
                << std::endl;
      mesh.cut(cutAxis, cutVoxel);
      std::cout << "CUT " << cutId << " APPLIED " << std::endl;
      saveDual("dual.vtu", mesh);
    }
    std::cout << "DONE CUTTING " << std::endl;
#endif

    mesh.updateBoundaryNormals();
    primalRegions = buildPrimalRegions(mesh);

    // mesh.cut(0, mesh.bounds() / 7);
    // mesh.cut(0, (6 * mesh.bounds()) / 7);
    // mid = mesh.bounds() / 7;
    // mesh.cut(2, mid);
    // mid.x() *= 6;
    // mesh.cut(2, mid);
    // mid.y() *= 2;
    // mid.z() *= 2;
    // for (Axis d = 1; d < DIMENSION; d++) {
    //   mesh.cut(d, mid);
    // }

    // Voxel t(mesh.bounds().x() - 8, 5, 5);
    // mesh.cut(0, t);

    // mid = mesh.bounds() / 2;
    // mid.x() /= 2;
    // mid.y() *= 1.5;
    // mid.z() *= 1.3;
    // for (Axis d = 0; d < DIMENSION; d++) {
    //   mesh.cut(d, mid);
    // }

    // mid = Voxel(2, 2, mesh.bounds().z() - 8);
    // assert(mesh.cut(2, mid));
    // mesh.cut(0, mesh.bounds() / 7);
    // mesh.cut(0, (6 * mesh.bounds()) / 7);

    // mesh.cut(2, mesh.bounds() / 4);
    // Voxel cut = (3 * mesh.bounds()) / 4;
    // cut.z() -= 11;
    // mesh.cut(2, cut);

    // for (Axis d = 0; d < DIMENSION; d++) {
    //   mesh.saveDotfile(d, "region_adjacency" + std::to_string(d) + ".dot");
    // }

    saveDual("dual.vtu", mesh);

#define COMPUTEPRIMALS
#ifdef COMPUTEPRIMALS
    size_t i = 0;

    std::vector<std::string> testFiles;
    std::vector<std::string> cubifierFiles;
    std::vector<std::string> projectionFiles;

    for (PrimalRegion &pr : primalRegions) {
      SurfaceMesh surfaceMesh(pr);

      std::string testFile = "test" + std::to_string(i) + ".vtu";
      surfaceMesh.exportMesh(testFile);
      testFiles.push_back(testFile);

      Cubifier cubifier(surfaceMesh);
      cubifier.computeHeuristics();

      std::string cubifierFile = "cubifier" + std::to_string(i) + ".vtu";
      cubifier.exportMesh(cubifierFile);
      cubifierFiles.push_back(cubifierFile);

      std::string projectionFile =
          "cubifierproject" + std::to_string(i) + ".vtu";
      cubifier.exportProjection(projectionFile, 0.1);
      projectionFiles.push_back(projectionFile);

      i++;
    }

    // Generate one PVD per type
    exportPVD("test.pvd", testFiles);
    exportPVD("cubifier.pvd", cubifierFiles);
    exportPVD("cubifierproject.pvd", projectionFiles);
#endif
  } catch (const std::exception &e) {
    std::cerr << "ERROR WITH " << e.what() << std::endl;
  }
  VoxelMeshSaver saver(mesh);

  std::vector<bool> junctionFlags(mesh.nbVoxel);
  std::fill(junctionFlags.begin(), junctionFlags.end(), false);
  for (auto voxel : junctions)
    junctionFlags[mesh.getId(voxel)] = true;

  std::vector<bool> cornerFlag(mesh.nbVoxel, false);

  std::vector<bool> allowedCutX(mesh.nbVoxel);
  std::vector<bool> allowedCutY(mesh.nbVoxel);
  std::vector<bool> allowedCutZ(mesh.nbVoxel);

  std::vector<bool> boundaryFlag(mesh.nbVoxel);

  std::vector<size_t> colors(mesh.nbVoxel);
  std::fill(colors.begin(), colors.end(), NO_DUAL_REGION);

  std::vector<double> boundaryXNormal(mesh.nbVoxel);
  std::vector<double> boundaryYNormal(mesh.nbVoxel);
  std::vector<double> noundaryZNormal(mesh.nbVoxel);

  std::vector<double> xNormal(mesh.nbVoxel);
  std::vector<double> yNormal(mesh.nbVoxel);
  std::vector<double> zNormal(mesh.nbVoxel);

  for (size_t i = 0; i < mesh.voxels.dimension(0); i++) {
    for (size_t j = 0; j < mesh.voxels.dimension(1); j++) {
      for (size_t k = 0; k < mesh.voxels.dimension(2); k++) {
        Voxel v(i, j, k);
        VoxelId id = mesh.getId(v);
        if (id == NO_VOXEL)
          continue;
        DualRegionId regionId = mesh.voxelToRegion(i, j, k);
        DualRegion &region = mesh.regions[regionId];
        colors[id] = regionId;

        boundaryXNormal[id] = getIntegerSignValue(region.boundaryNormals[0]);
        boundaryYNormal[id] = getIntegerSignValue(region.boundaryNormals[1]);
        noundaryZNormal[id] = getIntegerSignValue(region.boundaryNormals[2]);

        xNormal[id] = getIntegerSignValue(region.facesNormals[0]);
        yNormal[id] = getIntegerSignValue(region.facesNormals[1]);
        zNormal[id] = getIntegerSignValue(region.facesNormals[2]);

        boundaryFlag[id] = mesh.voxelBoundaryFlag(i, j, k);

        allowedCutX[id] = mesh.isCutAllowed(0, v);
        allowedCutY[id] = mesh.isCutAllowed(1, v);
        allowedCutZ[id] = mesh.isCutAllowed(2, v);
      }
    }
  }

  saver.addField("boundaryFlag", boundaryFlag);
  saver.addField("region", colors);
  saver.addField("xBoundaryNormal", boundaryXNormal);
  saver.addField("yBoundaryNormal", boundaryYNormal);
  saver.addField("zBoundaryNormal", noundaryZNormal);
  saver.addField("xNormal", xNormal);
  saver.addField("yNormal", yNormal);
  saver.addField("zNormal", zNormal);
  saver.addField("junctionFlag", junctionFlags);
  saver.addField("allowedCutX", allowedCutX);
  saver.addField("allowedCutY", allowedCutY);
  saver.addField("allowedCutZ", allowedCutZ);

#ifdef COMPUTEPRIMALS
  std::vector<double> primalRegionId(mesh.nbVoxel, NO_PRIMAL_REGION);
  for (PrimalRegion &p : primalRegions)
    for (Voxel v : p.voxels) {
      assert(primalRegionId[mesh.getId(v)] == NO_PRIMAL_REGION);
      primalRegionId[mesh.getId(v)] = p.id;
      for (const Voxel &c : p.corners)
        if (c == v)
          cornerFlag[mesh.getId(v)] = true;
    }
  saver.addField("primalRegionId", primalRegionId);
  saver.addField("cornerFlag", cornerFlag);
#endif

  saver.saveMesh();
}
