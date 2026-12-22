#include "Export.hpp"

#include "BoundaryDistance.hpp"
#include "MeshExporter.hpp"
#include "PvdWriter.hpp"
#include "RegionExporter.hpp"
#include "VoxelExporter.hpp"

#include <algorithm>
#include <numeric>
#include <unordered_map>

namespace
{

using Index3 = VoxelMesh::Index3;
using Vec3i = Eigen::Vector3i;
using DualInfo = VoxelMeshCutter::DualInfo;

Vec3i toVec3i(const Index3& v) { return v.cast<int>().matrix(); }

Index3 regionCountPerAxis(const std::array<VoxelMeshCutter::RegionSet, 3>& sets)
{
    return {static_cast<VoxelMesh::Index>(sets[0].size()), static_cast<VoxelMesh::Index>(sets[1].size()),
            static_cast<VoxelMesh::Index>(sets[2].size())};
}

template <typename T>
std::int32_t asInt(T value)
{
    return static_cast<std::int32_t>(value);
}

/// The dual regions, their indices and DualInfo.
struct DualTable
{
    std::vector<MeshRegion*> duals;
    std::unordered_map<const MeshRegion*, int> indexOf;
    std::vector<DualInfo> infos;
    std::vector<int> primaryCount; // per dual: primary regions it is a corner of

    explicit DualTable(VoxelMeshCutter& cutter)
        : duals(cutter.dualRegions()), infos(cutter.dualInfos()), primaryCount(duals.size(), 0)
    {
        for (std::size_t d = 0; d < duals.size(); ++d)
            indexOf[duals[d]] = static_cast<int>(d);
        for (const auto& primary : cutter.primaryRegions())
            for (const MeshRegion* dual : primary.duals)
                ++primaryCount[indexOf.at(dual)];
    }
};

// --- Per-voxel fields ------------------------------------------------------------

struct CutterVoxelFields
{
    explicit CutterVoxelFields(const VoxelMesh& mesh)
        : cell(mesh, Vec3i::Constant(-1)), cutFaces(mesh, 0), visibility(mesh, Vec3i::Zero()),
          canCut(mesh, Vec3i::Zero()), boundaryDepth(mesh, 0), boundaryManhattan(mesh, 0),
          dual(mesh, -1), dualVoxels(mesh, 0),
          dualNeighbours(mesh, 0), dualParents(mesh, Vec3i::Zero()), dualChildren(mesh, Vec3i::Zero()),
          dualNode(mesh, Eigen::Vector3d::Zero()), dualNodeCorner(mesh, Vec3i::Constant(-1)),
          dualTarget(mesh, Eigen::Vector3d::Zero()), isNode(mesh, 0), primaryCorner(mesh, -1)
    {
    }

    void addTo(VoxelExporter& exporter) const
    {
        exporter.addField("cell", cell)
            .addField("cutFaces", cutFaces)
            .addField("visibility", visibility)
            .addField("canCut", canCut)
            .addField("boundaryDistance", boundaryDistance)
            .addField("boundaryDepth", boundaryDepth)
            .addField("boundaryManhattan", boundaryManhattan)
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
    }

    VoxelField<Vec3i> cell;
    VoxelField<std::int32_t> cutFaces;
    VoxelField<Vec3i> visibility, canCut;
    BoundaryDistances boundaryDistance;
    VoxelField<std::int32_t> boundaryDepth, boundaryManhattan;
    VoxelField<std::int32_t> dual, dualVoxels, dualNeighbours;
    VoxelField<Vec3i> dualParents, dualChildren;
    VoxelField<Eigen::Vector3d> dualNode, dualTarget;
    VoxelField<Vec3i> dualNodeCorner;
    VoxelField<std::int32_t> isNode;
    VoxelField<std::int32_t> primary, primaryCorner;
};

void fillBoundaryFields(const VoxelMesh& mesh, CutterVoxelFields& fields)
{
    fields.boundaryDistance = boundaryDistances(mesh);
    fields.boundaryManhattan = manhattanBoundaryDistances(mesh);
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    {
        const Index3& ijk = mesh.position(v);
        fields.boundaryDepth(ijk) = boundaryDepth(fields.boundaryDistance(ijk));
    }
}

void fillVoxelFlags(const VoxelMeshCutter& cutter, VoxelId v, CutterVoxelFields& fields)
{
    const Index3& ijk = cutter.mesh().position(v);
    fields.cell(ijk) = toVec3i(ijk);
    fields.cutFaces(ijk) = cutter.cutFaces(v);
    for (const Axis axis : allAxes)
    {
        fields.visibility(ijk)[axisIndex(axis)] = cutter.isVisible(v, axis) ? 1 : 0;
        fields.canCut(ijk)[axisIndex(axis)] = cutter.canCut(v, axis) ? 1 : 0;
    }
}

void fillDualFields(const VoxelMeshCutter& cutter, const DualTable& table, CutterVoxelFields& fields)
{
    const VoxelMesh& mesh = cutter.mesh();
    for (std::size_t d = 0; d < table.duals.size(); ++d)
    {
        const MeshRegion& dual = *table.duals[d];
        const DualInfo& info = table.infos[d];
        const auto neighbourCount = asInt(cutter.dualNeighbours(dual).size());
        for (const VoxelId v : dual.voxels())
        {
            const Index3& ijk = mesh.position(v);
            fillVoxelFlags(cutter, v, fields);
            fields.dual(ijk) = asInt(d);
            fields.dualVoxels(ijk) = asInt(dual.size());
            fields.dualNeighbours(ijk) = neighbourCount;
            fields.dualParents(ijk) = toVec3i(regionCountPerAxis(info.parents));
            fields.dualChildren(ijk) = toVec3i(regionCountPerAxis(info.children));
            fields.dualNode(ijk) = mesh.cornerPosition(info.node);
            fields.dualNodeCorner(ijk) = toVec3i(info.node);
            fields.dualTarget(ijk) = info.target;
            const Index3 nodeOffset = info.node - ijk;
            fields.isNode(ijk) = (nodeOffset >= 0).all() && (nodeOffset <= 1).all() ? 1 : 0;
        }
    }
}

void fillPrimaryFields(const VoxelMeshCutter& cutter, CutterVoxelFields& fields)
{
    fields.primary = cutter.primaryRegionField();
    for (const auto& primary : cutter.primaryRegions())
        for (const VoxelId v : primary.region->voxels())
        {
            const auto corner = std::find(primary.duals.begin(), primary.duals.end(), &cutter.dualRegionOf(v));
            if (corner != primary.duals.end())
                fields.primaryCorner(cutter.mesh().position(v)) = asInt(corner - primary.duals.begin());
        }
}

CutterVoxelFields collectVoxelFields(const VoxelMeshCutter& cutter, const DualTable& table)
{
    CutterVoxelFields fields(cutter.mesh());
    fillBoundaryFields(cutter.mesh(), fields);
    fillDualFields(cutter, table, fields);
    fillPrimaryFields(cutter, fields);
    return fields;
}

// --- Files of exportAll ------------------------------------------------------------

std::string writeVoxels(const VoxelMesh& mesh, const CutterVoxelFields& fields, const std::string& prefix)
{
    VoxelExporter exporter(mesh);
    fields.addTo(exporter);
    exporter.write(prefix + "_voxels.vtu");
    return prefix + "_voxels.vtu";
}

std::string writeRegions(const std::vector<const MeshRegion*>& regions, const CutterVoxelFields& fields,
                         const std::string& path)
{
    writeRegionsPvd(regions, path, [&](VoxelExporter& exporter, std::size_t) { fields.addTo(exporter); });
    return path;
}

/// Every voxel with the primary region the nodes and edge paths give it (-1:
/// none) and its dual region.
std::string writeBoundaryAssigned(const VoxelMeshCutter& cutter, const CutterVoxelFields& fields,
                                  const std::string& prefix)
{
    VoxelExporter exporter(cutter.mesh());
    exporter.addField("primary", cutter.claimedPrimaryRegionField()).addField("dual", fields.dual);
    exporter.write(prefix + "_boundary_assigned.vtu");
    return prefix + "_boundary_assigned.vtu";
}

/// Every voxel with its primary region after the nodes, the edge paths and the
/// interfaces (-1: none), and its dual region.
std::string writeInterfaces(const VoxelMeshCutter& cutter, const CutterVoxelFields& fields,
                            const std::string& prefix)
{
    VoxelExporter exporter(cutter.mesh());
    exporter.addField("primary", cutter.interfacePrimaryRegionField()).addField("dual", fields.dual);
    exporter.write(prefix + "_interfaces.vtu");
    return prefix + "_interfaces.vtu";
}

/// Every voxel with its final primary region, after the flood (-1: none), and
/// its dual region.
std::string writeAfterFlooding(const VoxelMeshCutter& cutter, const CutterVoxelFields& fields,
                               const std::string& prefix)
{
    VoxelExporter exporter(cutter.mesh());
    exporter.addField("primary", cutter.primaryRegionField()).addField("dual", fields.dual);
    exporter.write(prefix + "_after_flooding.vtu");
    return prefix + "_after_flooding.vtu";
}

std::string writeCuts(const VoxelMeshCutter& cutter, const std::string& prefix)
{
    const QuadMesh& cuts = cutter.cuts();
    IntField axis("axis");
    for (const std::int32_t cut : cuts.groups())
        axis.add(axisIndex(cutter.cutAxis(cut)));
    writeCellMesh(cuts, prefix + "_cuts.vtu", "cut", {axis});
    return prefix + "_cuts.vtu";
}

std::string writeNodes(const VoxelMeshCutter& cutter, const DualTable& table, const std::string& prefix)
{
    std::vector<Eigen::Vector3d> points;
    RealField target("target", {}, 3);
    IntField index("dual"), corner("corner", {}, 3), parents("parents", {}, 3),
        children("children", {}, 3), neighbours("neighbours"), voxels("voxels"), primaries("primaries");
    for (std::size_t d = 0; d < table.duals.size(); ++d)
    {
        const DualInfo& info = table.infos[d];
        points.push_back(cutter.mesh().cornerPosition(info.node));
        index.add(asInt(d));
        corner.addTuple(info.node);
        target.addTuple(info.target);
        parents.addTuple(regionCountPerAxis(info.parents));
        children.addTuple(regionCountPerAxis(info.children));
        neighbours.add(asInt(cutter.dualNeighbours(*table.duals[d]).size()));
        voxels.add(asInt(table.duals[d]->size()));
        primaries.add(table.primaryCount[d]);
    }
    writePoints(points, prefix + "_nodes.vtu",
                {index, corner, parents, children, neighbours, voxels, primaries}, {target});
    return prefix + "_nodes.vtu";
}

Polyline edgePolyline(const VoxelMesh& mesh, const VoxelMeshCutter::PrimaryEdge& edge)
{
    Polyline line;
    for (const VoxelMesh::Index corner : edge.path)
        line.push_back(mesh.cornerPosition(mesh.cornerFromIndex(corner)));
    return line;
}

std::string writeEdges(const VoxelMeshCutter& cutter, const DualTable& table, const std::string& prefix)
{
    std::vector<Polyline> lines;
    IntField index("edge"), axis("axis"), dual0("dual0"), dual1("dual1"), length("length"), primaries("primaries");
    RealField weight("weight");
    for (std::size_t e = 0; e < cutter.primaryEdges().size(); ++e)
    {
        const auto& edge = cutter.primaryEdges()[e];
        lines.push_back(edgePolyline(cutter.mesh(), edge));
        index.add(asInt(e));
        axis.add(axisIndex(edge.axis));
        dual0.add(table.indexOf.at(edge.duals[0]));
        dual1.add(table.indexOf.at(edge.duals[1]));
        length.add(asInt(edge.path.size()) - 1);
        primaries.add(asInt(edge.primaries.size()));
        weight.add(std::accumulate(edge.weights.begin(), edge.weights.end(), 0.0));
    }
    writePolylines(lines, prefix + "_edges.vtu", {index, axis, dual0, dual1, length, primaries}, {weight});
    return prefix + "_edges.vtu";
}

/// One line per step of every edge path, with its edge and its weight.
std::string writeEdgeSteps(const VoxelMeshCutter& cutter, const std::string& prefix)
{
    std::vector<Polyline> lines;
    IntField index("edge");
    RealField weight("weight");
    for (std::size_t e = 0; e < cutter.primaryEdges().size(); ++e)
    {
        const auto& edge = cutter.primaryEdges()[e];
        const Polyline line = edgePolyline(cutter.mesh(), edge);
        for (std::size_t i = 0; i < edge.weights.size(); ++i)
        {
            lines.push_back({line[i], line[i + 1]});
            index.add(asInt(e));
            weight.add(edge.weights[i]);
        }
    }
    writePolylines(lines, prefix + "_edge_steps.vtu", {index}, {weight});
    return prefix + "_edge_steps.vtu";
}

std::string writePrimarySkins(const VoxelMeshCutter& cutter, const std::string& prefix)
{
    const auto& primaries = cutter.primaryRegions();
    const std::string path = prefix + "_primary_skins.pvd";
    writePvd(path, primaries.size(), [&](std::size_t i, const std::string& file) {
        const auto& primary = primaries[i];
        const std::size_t quads = primary.region->boundaries().cellCount();
        // Sides are missing when the primary regions failed before labelling them.
        std::vector<std::int32_t> sides(quads, VoxelMeshCutter::Unlabelled);
        if (primary.skinFaces.size() == quads)
            sides.assign(primary.skinFaces.begin(), primary.skinFaces.end());
        const IntField side("side", sides);
        const IntField region("region", std::vector<std::int32_t>(quads, asInt(i)));
        writeCellMesh(primary.region->boundaries(), file, "kind", {side, region});
    });
    return path;
}

// --- Parametrizations ------------------------------------------------------------

/// Each node at its (u, v, w), moved by the region's coordinates.
std::vector<Eigen::Vector3d> nodePositions(const Cubifier& cubifier, const Index3& coordinates)
{
    const Eigen::Vector3d offset = coordinates.cast<double>().matrix();
    std::vector<Eigen::Vector3d> positions;
    for (std::size_t node = 0; node < cubifier.nodeCount(); ++node)
        positions.push_back(cubifier.parametric()[node] + offset);
    return positions;
}

void addNodeFields(const Cubifier& cubifier, VtuGrid& grid)
{
    RealField uvw("uvw", {}, 3), position("position", {}, 3);
    IntField kind("kind");
    for (std::size_t node = 0; node < cubifier.nodeCount(); ++node)
    {
        uvw.addTuple(cubifier.parametric()[node]);
        position.addTuple(cubifier.nodePosition(static_cast<int>(node)));
        kind.add(cubifier.nodeKinds()[node]);
    }
    grid.addPointField(uvw);
    grid.addPointField(position);
    grid.addPointField(kind);
}

/// The metric fields of `voxels`, in that order, from `heuristic`: the same
/// in _heuristic.vtu (every voxel) and _parametric.pvd (each hexahedron's
/// voxel). NaN (inverted 0) for a voxel without a hexahedron.
template <typename AddField>
void addMetricFields(const CutHeuristic& heuristic, const std::vector<VoxelId>& voxels, AddField&& add)
{
    RealField jacobian("jacobian"), scaledJacobian("scaledJacobian"),
        normalizedDistortion("normalizedDistortion"), parametricVolume("parametricVolume"),
        cutHeuristic("cutHeuristic"), smoothedHeuristic("smoothedHeuristic");
    IntField inverted("inverted");
    for (const VoxelId v : voxels)
    {
        jacobian.add(heuristic.jacobian[v]);
        inverted.add(heuristic.jacobian[v] <= 0.0 ? 1 : 0);
        scaledJacobian.add(heuristic.scaledJacobian[v]);
        normalizedDistortion.add(heuristic.normalizedDistortion[v]);
        parametricVolume.add(heuristic.parametricVolume[v]);
        cutHeuristic.add(heuristic.cutHeuristic[v]);
        smoothedHeuristic.add(heuristic.smoothedHeuristic[v]);
    }
    add(jacobian);
    add(inverted);
    add(scaledJacobian);
    add(normalizedDistortion);
    add(parametricVolume);
    add(cutHeuristic);
    add(smoothedHeuristic);
}

void addHexFields(const Cubifier& cubifier, const CutHeuristic& heuristic, const Index3& coordinates,
                  VtuGrid& grid)
{
    const std::size_t hexCount = cubifier.hexes().size();
    IntField voxelId("voxelId", cubifier.hexVoxels());
    IntField region("region", std::vector<std::int32_t>(hexCount, asInt(cubifier.primaryIndex())));
    IntField coordinateField("coordinates", {}, 3);
    for (std::size_t h = 0; h < hexCount; ++h)
        coordinateField.addTuple(coordinates);
    grid.addCellField(voxelId);
    grid.addCellField(region);
    grid.addCellField(coordinateField);
    addMetricFields(heuristic, cubifier.hexVoxels(), [&](const auto& field) { grid.addCellField(field); });
}

void writeCubifier(const Cubifier& cubifier, const CutHeuristic& heuristic, const std::string& path,
                   const Index3& coordinates)
{
    VtuGrid grid = makeVtuGrid(nodePositions(cubifier, coordinates), cubifier.hexes());
    addNodeFields(cubifier, grid);
    addHexFields(cubifier, heuristic, coordinates, grid);
    grid.write(path);
}

} // namespace

std::vector<std::string> exportAll(VoxelMeshCutter& cutter, const std::string& prefix)
{
    const DualTable table(cutter);
    const CutterVoxelFields fields = collectVoxelFields(cutter, table);

    std::vector<const MeshRegion*> primaryRegions;
    for (const auto& primary : cutter.primaryRegions())
        primaryRegions.push_back(primary.region.get());

    return {writeVoxels(cutter.mesh(), fields, prefix),
            writeRegions({table.duals.begin(), table.duals.end()}, fields, prefix + "_dual.pvd"),
            writeRegions(primaryRegions, fields, prefix + "_primary.pvd"),
            writeBoundaryAssigned(cutter, fields, prefix),
            writeInterfaces(cutter, fields, prefix),
            writeAfterFlooding(cutter, fields, prefix),
            writeCuts(cutter, prefix),
            writeNodes(cutter, table, prefix),
            writeEdges(cutter, table, prefix),
            writeEdgeSteps(cutter, prefix),
            writePrimarySkins(cutter, prefix)};
}

std::vector<std::string> exportParametric(const std::vector<Cubifier>& cubifiers, const CutHeuristic& heuristic,
                                          const std::string& prefix)
{
    const std::vector<Index3> coordinates =
        cubifiers.empty() ? std::vector<Index3>{} : cubifiers.front().cutter().primaryRegionCoordinates();

    const std::string path = prefix + "_parametric.pvd";
    writePvd(path, cubifiers.size(), [&](std::size_t i, const std::string& file) {
        writeCubifier(cubifiers[i], heuristic, file, coordinates[cubifiers[i].primaryIndex()]);
    });
    return {path};
}

std::vector<std::string> exportCutCandidate(const VoxelMesh& mesh, const CutCandidate& candidate,
                                            const std::string& prefix)
{
    enum Role : std::int32_t
    {
        CenterVoxel = 0,
        DualNode = 1,
        Seed = 2,
        Barycenter = 3,
        ClusterVoxel = 4,
    };
    std::vector<Eigen::Vector3d> points{mesh.voxelCenter(candidate.worst), mesh.cornerPosition(candidate.node),
                                        candidate.barycenter};
    IntField role("role", {CenterVoxel, DualNode, Barycenter});
    for (const VoxelId seed : candidate.axisSeeds)
        if (seed != EMPTY_VOXEL)
        {
            points.push_back(mesh.voxelCenter(seed));
            role.add(Seed);
        }
    for (const VoxelId v : candidate.cluster)
    {
        points.push_back(mesh.voxelCenter(v));
        role.add(ClusterVoxel);
    }
    const std::string path = prefix + "_next_cut.vtu";
    writePoints(points, path, {role});
    return {path};
}

std::vector<std::string> exportCutPlan(const VoxelMesh& mesh, const CutHeuristic& heuristic,
                                       const CutPlan& plan, const std::string& prefix)
{
    std::vector<std::int32_t> inCluster(static_cast<std::size_t>(mesh.voxelCount()), 0);
    for (const VoxelId v : plan.cluster)
        inCluster[static_cast<std::size_t>(v)] = 1;
    const std::string voxelPath = prefix + "_heuristic.vtu";
    std::vector<VoxelId> everyVoxel(static_cast<std::size_t>(mesh.voxelCount()));
    std::iota(everyVoxel.begin(), everyVoxel.end(), VoxelId{0});
    VoxelExporter exporter(mesh);
    exporter.addField(IntField("primary", {heuristic.primary.begin(), heuristic.primary.end()}));
    addMetricFields(heuristic, everyVoxel, [&](const auto& field) { exporter.addField(field); });
    exporter.addField(IntField("cluster", inCluster)).write(voxelPath);

    enum Role : std::int32_t
    {
        Start = 0,
        CutSeed = 1,
        ClusterVoxel = 2,
        Barycenter = 3,
        Projection = 4,
        Boundary = 5,
    };
    std::vector<Eigen::Vector3d> points;
    IntField role("role");
    if (plan.start != EMPTY_VOXEL)
    {
        points.push_back(mesh.voxelCenter(plan.start));
        role.add(Start);
    }
    for (const CutPlan::AxisCut& cut : plan.cuts)
    {
        points.push_back(mesh.voxelCenter(cut.halfway.seed));
        role.add(CutSeed);
    }
    for (const VoxelId v : plan.cluster)
    {
        points.push_back(mesh.voxelCenter(v));
        role.add(ClusterVoxel);
    }
    if (plan.start != EMPTY_VOXEL)
    {
        points.push_back(plan.barycenter);
        role.add(Barycenter);
    }
    if (plan.otherDual)
    {
        points.push_back(plan.projection);
        role.add(Projection);
    }
    IntField axis("axis", std::vector<std::int32_t>(points.size(), -1));
    for (std::size_t c = 0; c < plan.cuts.size(); ++c)
        axis.values[(plan.start != EMPTY_VOXEL ? 1 : 0) + c] = axisIndex(plan.cuts[c].axis);
    for (const CutPlan::AxisCut& cut : plan.cuts)
    {
        points.push_back(cut.boundary);
        role.add(Boundary);
        axis.add(axisIndex(cut.axis));
    }

    const std::string pointPath = prefix + "_next_cut.vtu";
    writePoints(points, pointPath, {role, axis});
    return {voxelPath, pointPath};
}
