#include "Export.hpp"

#include "BoundaryDistance.hpp"

#include "PolylineExporter.hpp"
#include "PvdWriter.hpp"
#include "QuadMeshExporter.hpp"
#include "RegionExporter.hpp"
#include "VoxelExporter.hpp"

#include <vtkCellType.h>
#include <vtkDoubleArray.h>
#include <vtkIntArray.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>

namespace
{

using Index3 = VoxelMesh::Index3;
using Vec3i = Eigen::Vector3i;

Vec3i toVec3i(const Index3& v) { return v.cast<int>().matrix(); }

void append(std::vector<std::int32_t>& out, const Index3& v)
{
    for (int a = 0; a < 3; ++a)
        out.push_back(static_cast<std::int32_t>(v[a]));
}

/// Per axis: how many regions in `sets`.
Index3 counts(const std::array<VoxelMeshCutter::RegionSet, 3>& sets)
{
    return {static_cast<VoxelMesh::Index>(sets[0].size()),
            static_cast<VoxelMesh::Index>(sets[1].size()),
            static_cast<VoxelMesh::Index>(sets[2].size())};
}

} // namespace

std::vector<std::string> exportAll(VoxelMeshCutter& cutter, const std::string& prefix)
{
    const VoxelMesh& mesh = cutter.mesh();
    std::vector<std::string> written;

    // --- Dual regions -------------------------------------------------------
    const std::vector<MeshRegion*> duals = cutter.dualRegions();
    std::unordered_map<const MeshRegion*, int> dualIndex;
    std::vector<VoxelMeshCutter::DualInfo> infos;
    for (std::size_t d = 0; d < duals.size(); ++d)
    {
        dualIndex[duals[d]] = static_cast<int>(d);
        infos.push_back(cutter.dualInfo(*duals[d]));
    }

    const auto& primaries = cutter.primaryRegions();
    std::vector<int> primariesOfDual(duals.size(), 0);
    for (const auto& p : primaries)
        for (const MeshRegion* d : p.duals)
            ++primariesOfDual[static_cast<std::size_t>(dualIndex.at(d))];

    // --- Per-voxel fields ---------------------------------------------------
    VoxelField<Vec3i> cell(mesh, Vec3i::Constant(-1));
    VoxelField<std::int32_t> cutFaces(mesh, 0), dual(mesh, -1), dualVoxels(mesh, 0),
        dualNeighbours(mesh, 0), isNode(mesh, 0), primaryCorner(mesh, -1);
    VoxelField<Vec3i> dualParents(mesh, Vec3i::Zero()), dualChildren(mesh, Vec3i::Zero()),
        dualNodeCorner(mesh, Vec3i::Constant(-1)), dualTarget(mesh, Vec3i::Constant(-1)),
        visibility(mesh, Vec3i::Zero()), canCut(mesh, Vec3i::Zero());
    const BoundaryDistances boundary = boundaryDistances(mesh);
    VoxelField<std::int32_t> depth(mesh, 0);
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
        depth(mesh.position(v)) = boundaryDepth(boundary(mesh.position(v)));
    VoxelField<Eigen::Vector3d> dualNode(mesh, Eigen::Vector3d::Zero());
    const VoxelField<std::int32_t> primary = cutter.primaryRegionField();

    for (std::size_t d = 0; d < duals.size(); ++d)
    {
        const VoxelMeshCutter::DualInfo& info = infos[d];
        const auto neighbours = static_cast<std::int32_t>(cutter.dualNeighbours(*duals[d]).size());
        for (const VoxelId v : duals[d]->voxels())
        {
            const Index3& ijk = mesh.position(v);
            cell(ijk) = toVec3i(ijk);
            cutFaces(ijk) = cutter.cutFaces(v);
            for (int a = 0; a < 3; ++a)
            {
                visibility(ijk)[a] = cutter.isVisible(v, static_cast<Axis>(a)) ? 1 : 0;
                canCut(ijk)[a] = cutter.canCut(v, static_cast<Axis>(a)) ? 1 : 0;
            }
            dual(ijk) = static_cast<std::int32_t>(d);
            dualVoxels(ijk) = static_cast<std::int32_t>(duals[d]->size());
            dualNeighbours(ijk) = neighbours;
            dualParents(ijk) = toVec3i(counts(info.parents));
            dualChildren(ijk) = toVec3i(counts(info.children));
            dualNode(ijk) = mesh.cornerPosition(info.node);
            dualNodeCorner(ijk) = toVec3i(info.node);
            dualTarget(ijk) = toVec3i(info.target);
            const Index3 rel = info.node - ijk;
            isNode(ijk) = (rel >= 0).all() && (rel <= 1).all() ? 1 : 0;
        }
    }
    for (const auto& p : primaries)
        for (int c = 0; c < 8; ++c)
            for (const VoxelId v : p.region->voxels())
                if (&cutter.dualRegionOf(v) == p.duals[static_cast<std::size_t>(c)])
                    primaryCorner(mesh.position(v)) = c;

    auto addVoxelFields = [&](VoxelExporter& e) {
        e.addField("cell", cell)
            .addField("cutFaces", cutFaces)
            .addField("visibility", visibility)
            .addField("canCut", canCut)
            .addField("boundaryDistance", boundary)
            .addField("boundaryDepth", depth)
            .addField("dual", dual)
            .addField("dualVoxels", dualVoxels)
            .addField("dualNeighbours", dualNeighbours)
            .addField("dualParents", dualParents)
            .addField("dualChildren", dualChildren)
            .addField("dualNode", dualNode)
            .addField("dualNodeCorner", dualNodeCorner)
            .addField("dualTarget", dualTarget)
            .addField("isNode", isNode)
            .addField("primary", primary)
            .addField("primaryCorner", primaryCorner);
    };

    {
        VoxelExporter e(mesh);
        addVoxelFields(e);
        e.write(prefix + "_voxels.vtu");
        written.push_back(prefix + "_voxels.vtu");
    }

    writeRegionsPvd({duals.begin(), duals.end()}, prefix + "_dual.pvd",
                    [&](VoxelExporter& e, std::size_t) { addVoxelFields(e); });
    written.push_back(prefix + "_dual.pvd");

    std::vector<const MeshRegion*> primaryRegions;
    for (const auto& p : primaries)
        primaryRegions.push_back(p.region.get());
    writeRegionsPvd(primaryRegions, prefix + "_primary.pvd",
                    [&](VoxelExporter& e, std::size_t) { addVoxelFields(e); });
    written.push_back(prefix + "_primary.pvd");

    // --- Cuts -----------------------------------------------------------------
    {
        const QuadMesh& cuts = cutter.cuts();
        CellField axis("axis", {});
        for (std::size_t q = 0; q < cuts.quadCount(); ++q)
            axis.values.push_back(
                static_cast<std::int32_t>(cutter.cutAxis(cuts.group(static_cast<QuadMesh::QuadId>(q)))));
        writeQuadMesh(cuts, prefix + "_cuts.vtu", "cut", {axis});
        written.push_back(prefix + "_cuts.vtu");
    }

    // --- Nodes: one point per dual region -------------------------------------
    {
        std::vector<Eigen::Vector3d> points;
        CellField index("dual", {}), corner("corner", {}, 3), target("target", {}, 3),
            parents("parents", {}, 3), children("children", {}, 3), neighbours("neighbours", {}),
            voxels("voxels", {}), primaryCount("primaries", {});
        for (std::size_t d = 0; d < duals.size(); ++d)
        {
            const VoxelMeshCutter::DualInfo& info = infos[d];
            points.push_back(mesh.cornerPosition(info.node));
            index.values.push_back(static_cast<std::int32_t>(d));
            append(corner.values, info.node);
            append(target.values, info.target);
            append(parents.values, counts(info.parents));
            append(children.values, counts(info.children));
            neighbours.values.push_back(
                static_cast<std::int32_t>(cutter.dualNeighbours(*duals[d]).size()));
            voxels.values.push_back(static_cast<std::int32_t>(duals[d]->size()));
            primaryCount.values.push_back(primariesOfDual[d]);
        }
        writePoints(points, prefix + "_nodes.vtu",
                    {index, corner, target, parents, children, neighbours, voxels, primaryCount});
        written.push_back(prefix + "_nodes.vtu");
    }

    // --- Edges of the primary regions -------------------------------------------
    {
        std::vector<Polyline> lines;
        CellField index("edge", {}), axis("axis", {}), dual0("dual0", {}), dual1("dual1", {}),
            length("length", {}), shared("primaries", {});
        for (std::size_t e = 0; e < cutter.primaryEdges().size(); ++e)
        {
            const auto& edge = cutter.primaryEdges()[e];
            Polyline line;
            for (const VoxelMesh::Index c : edge.path)
                line.push_back(mesh.cornerPosition(mesh.cornerFromIndex(c)));
            lines.push_back(std::move(line));
            index.values.push_back(static_cast<std::int32_t>(e));
            axis.values.push_back(static_cast<std::int32_t>(edge.axis));
            dual0.values.push_back(dualIndex.at(edge.duals[0]));
            dual1.values.push_back(dualIndex.at(edge.duals[1]));
            length.values.push_back(static_cast<std::int32_t>(edge.path.size()) - 1);
            shared.values.push_back(static_cast<std::int32_t>(edge.primaries.size()));
        }
        writePolylines(lines, prefix + "_edges.vtu", {index, axis, dual0, dual1, length, shared});
        written.push_back(prefix + "_edges.vtu");
    }

    // --- Skins of the primary regions, colored by side ----------------------------
    writePvd(prefix + "_primary_skins.pvd", primaries.size(),
             [&](std::size_t i, const std::string& file) {
                 const auto& p = primaries[i];
                 CellField side("side", {p.skinFaces.begin(), p.skinFaces.end()});
                 CellField region("region", std::vector<std::int32_t>(
                                                p.skinFaces.size(), static_cast<std::int32_t>(i)));
                 writeQuadMesh(p.region->boundaries(), file, "kind", {side, region});
             });
    written.push_back(prefix + "_primary_skins.pvd");

    return written;
}

namespace
{

/// One Cubifier as a .vtu: points at the parametric (or world) positions.
void writeCubifier(const Cubifier& cubifier, const std::string& path, bool parametricPositions,
                   const VoxelMesh::Index3& coordinates)
{
    const Eigen::Vector3d offset = coordinates.cast<double>().matrix();
    const std::size_t n = cubifier.nodeCount();

    vtkNew<vtkPoints> points;
    points->SetDataTypeToDouble();
    points->SetNumberOfPoints(static_cast<vtkIdType>(n));
    vtkNew<vtkDoubleArray> uvw, position;
    uvw->SetName("uvw");
    uvw->SetNumberOfComponents(3);
    uvw->SetNumberOfTuples(static_cast<vtkIdType>(n));
    position->SetName("position");
    position->SetNumberOfComponents(3);
    position->SetNumberOfTuples(static_cast<vtkIdType>(n));
    vtkNew<vtkIntArray> kind;
    kind->SetName("kind");
    kind->SetNumberOfTuples(static_cast<vtkIdType>(n));
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto id = static_cast<vtkIdType>(i);
        const Eigen::Vector3d world = cubifier.nodePosition(static_cast<int>(i));
        const Eigen::Vector3d& param = cubifier.parametric()[i];
        const Eigen::Vector3d shifted = param + offset;
        points->SetPoint(id, parametricPositions ? shifted.data() : world.data());
        uvw->SetTuple(id, param.data());
        position->SetTuple(id, world.data());
        kind->SetValue(id, cubifier.nodeKinds()[i]);
    }

    vtkNew<vtkUnstructuredGrid> grid;
    grid->SetPoints(points);
    const auto hexCount = static_cast<vtkIdType>(cubifier.hexes().size());
    grid->AllocateExact(hexCount, 8 * hexCount);
    vtkNew<vtkIntArray> voxelId, inverted, region, coordinateArray;
    coordinateArray->SetName("coordinates");
    coordinateArray->SetNumberOfComponents(3);
    vtkNew<vtkDoubleArray> jacobian, scaledJacobian, distortion, normalized, minNormalized;
    scaledJacobian->SetName("scaledJacobian");
    distortion->SetName("distortion");
    distortion->SetNumberOfComponents(8);
    normalized->SetName("normalizedDistortion");
    normalized->SetNumberOfComponents(8);
    minNormalized->SetName("minNormalizedDistortion");
    const auto normalizedValues = cubifier.normalizedDistortions();
    const auto heuristic = cubifier.cutHeuristic();
    const int best = cubifier.bestCutHex();
    vtkNew<vtkDoubleArray> cutHeuristic;
    cutHeuristic->SetName("cutHeuristic");
    vtkNew<vtkIntArray> bestCut;
    bestCut->SetName("bestCut");
    voxelId->SetName("voxelId");
    inverted->SetName("inverted");
    region->SetName("region");
    jacobian->SetName("jacobian");
    for (std::size_t h = 0; h < cubifier.hexes().size(); ++h)
    {
        vtkIdType ids[8];
        for (int i = 0; i < 8; ++i)
            ids[i] = cubifier.hexes()[h][static_cast<std::size_t>(i)];
        grid->InsertNextCell(VTK_HEXAHEDRON, 8, ids);
        voxelId->InsertNextValue(cubifier.hexVoxels()[h]);
        jacobian->InsertNextValue(cubifier.jacobians()[h]);
        inverted->InsertNextValue(cubifier.jacobians()[h] <= 0.0 ? 1 : 0);
        region->InsertNextValue(static_cast<int>(cubifier.primaryIndex()));
        coordinateArray->InsertNextTuple3(static_cast<double>(coordinates[0]),
                                          static_cast<double>(coordinates[1]),
                                          static_cast<double>(coordinates[2]));
        scaledJacobian->InsertNextValue(cubifier.scaledJacobians()[h]);
        cutHeuristic->InsertNextValue(heuristic[h]);
        bestCut->InsertNextValue(static_cast<int>(h) == best ? 1 : 0);
        distortion->InsertNextTuple(cubifier.distortions()[h].data());
        normalized->InsertNextTuple(normalizedValues[h].data());
        minNormalized->InsertNextValue(
            *std::min_element(normalizedValues[h].begin(), normalizedValues[h].end()));
    }
    grid->GetPointData()->AddArray(uvw);
    grid->GetPointData()->AddArray(position);
    grid->GetPointData()->AddArray(kind);
    grid->GetCellData()->AddArray(voxelId);
    grid->GetCellData()->AddArray(jacobian);
    grid->GetCellData()->AddArray(inverted);
    grid->GetCellData()->AddArray(region);
    grid->GetCellData()->AddArray(coordinateArray);
    grid->GetCellData()->AddArray(scaledJacobian);
    grid->GetCellData()->AddArray(cutHeuristic);
    grid->GetCellData()->AddArray(bestCut);
    grid->GetCellData()->AddArray(distortion);
    grid->GetCellData()->AddArray(normalized);
    grid->GetCellData()->AddArray(minNormalized);

    vtkNew<vtkXMLUnstructuredGridWriter> writer;
    writer->SetFileName(path.c_str());
    writer->SetInputData(grid);
    writer->SetDataModeToAppended();
    writer->SetCompressorTypeToZLib();
    if (writer->Write() != 1)
        throw std::runtime_error("exportParametric: failed to write '" + path + "'");
}

} // namespace

std::vector<std::string> exportParametric(const std::vector<Cubifier>& cubifiers,
                                          const std::string& prefix)
{
    // Each region's cube is drawn at its coordinates in the adjacency graph.
    const std::vector<VoxelMesh::Index3> coords =
        cubifiers.empty() ? std::vector<VoxelMesh::Index3>{}
                          : cubifiers.front().cutter().primaryRegionCoordinates();

    for (const bool parametric : {true, false})
    {
        writePvd(prefix + (parametric ? "_parametric.pvd" : "_mapping.pvd"), cubifiers.size(),
                 [&](std::size_t i, const std::string& file) {
                     writeCubifier(cubifiers[i], file, parametric,
                                   coords[cubifiers[i].primaryIndex()]);
                 });
    }
    return {prefix + "_parametric.pvd", prefix + "_mapping.pvd"};
}
