#include "Cubifier.hpp"
#include "CutFinder.hpp"
#include "Export.hpp"
#include "TestUtils.hpp"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <set>
#include <unordered_map>

using test::Index3;
using test::makeBox;

namespace
{

void cutXYZ(VoxelMeshCutter& cutter, VoxelId seed)
{
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
        cutter.cut(seed, a);
}

/// Checks the parametrization is inside the unit cube, with corners and
/// edge paths where they belong.
void expectWellFormed(const Cubifier& c)
{
    const VoxelMeshCutter& cutter = c.cutter();
    const auto& region = cutter.primaryRegions()[c.primaryIndex()];
    const VoxelMesh& mesh = cutter.mesh();

    std::unordered_map<VoxelMesh::Index, int> nodeOf;
    for (std::size_t i = 0; i < c.nodeCount(); ++i)
        nodeOf[c.nodeCorners()[i]] = static_cast<int>(i);

    for (const auto& p : c.parametric())
    {
        ASSERT_TRUE(p.allFinite());
        EXPECT_GE(p.minCoeff(), -1e-6);
        EXPECT_LE(p.maxCoeff(), 1 + 1e-6);
    }
    for (int k = 0; k < 8; ++k)
    {
        const int node = nodeOf.at(mesh.cornerIndex(cutter.node(*region.duals[static_cast<std::size_t>(k)])));
        EXPECT_TRUE(c.parametric()[static_cast<std::size_t>(node)].isApprox(
            Eigen::Vector3d(k & 1, (k >> 1) & 1, (k >> 2) & 1)))
            << "corner " << k;
        EXPECT_EQ(c.nodeKinds()[static_cast<std::size_t>(node)], Cubifier::Corner);
    }
    for (int k = 0; k < 12; ++k)
    {
        const auto& path = cutter.primaryEdges()[static_cast<std::size_t>(region.edges[static_cast<std::size_t>(k)])].path;
        const int axis = VoxelMeshCutter::boxEdgeAxis(k);
        for (std::size_t s = 0; s < path.size(); ++s)
            EXPECT_NEAR(c.parametric()[static_cast<std::size_t>(nodeOf.at(path[s]))][axis],
                        static_cast<double>(s) / static_cast<double>(path.size() - 1), 1e-9);
    }
}

} // namespace

TEST(Cubifier, HexStiffnessProperties)
{
    std::array<Eigen::Vector3d, 8> X;
    const int corners[8][3] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
                               {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}};
    for (int i = 0; i < 8; ++i)
        X[static_cast<std::size_t>(i)] = Eigen::Vector3d(corners[i][0], corners[i][1], corners[i][2]) * 2.0;
    const auto K = Cubifier::hexStiffness(X);
    EXPECT_TRUE(K.isApprox(K.transpose()));
    EXPECT_LT(K.rowwise().sum().cwiseAbs().maxCoeff(), 1e-12); // constants are harmonic
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 8, 8>> eig(K);
    EXPECT_GT(eig.eigenvalues().minCoeff(), -1e-12);

    std::array<Eigen::Vector3d, 8> flat = X;
    for (auto& p : flat)
        p.z() = 0;
    EXPECT_THROW(Cubifier::hexStiffness(flat), CubifierError);
}

TEST(Cubifier, SolveHarmonicChainIsLinear)
{
    // Path graph 0 - 1 - 2 - 3 - 4 with ends fixed to 0 and 1.
    std::vector<Eigen::Triplet<double>> t;
    for (int i = 0; i < 4; ++i)
    {
        t.emplace_back(i, i, 1);
        t.emplace_back(i + 1, i + 1, 1);
        t.emplace_back(i, i + 1, -1);
        t.emplace_back(i + 1, i, -1);
    }
    Eigen::SparseMatrix<double> K(6, 6); // node 5 is isolated
    K.setFromTriplets(t.begin(), t.end());
    std::vector<bool> fixed{true, false, false, false, true, false};
    std::vector<double> values{0, 0, 0, 0, 1, 0};
    EXPECT_EQ(Cubifier::solveHarmonic(K, fixed, values), 1u);
    for (int i = 0; i < 5; ++i)
    {
        EXPECT_NEAR(values[static_cast<std::size_t>(i)], i / 4.0, 1e-9);
        EXPECT_TRUE(fixed[static_cast<std::size_t>(i)]);
    }
    EXPECT_FALSE(fixed[5]);
}

TEST(Cubifier, BoxMapsLinearly)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(1, 1, 1));
    cutter.computePrimaryRegions();
    const Cubifier c(cutter, 0);

    EXPECT_EQ(c.nodeCount(), 125u);
    EXPECT_EQ(c.hexes().size(), 64u);
    EXPECT_EQ(c.conflicts(), 0);
    EXPECT_EQ(c.invertedCount(), 0);
    for (std::size_t i = 0; i < c.nodeCount(); ++i)
        EXPECT_LT((c.parametric()[i] - c.nodePosition(static_cast<int>(i)) / 4.0).norm(), 1e-6);
    int kinds[4] = {};
    for (const auto k : c.nodeKinds())
        ++kinds[k];
    EXPECT_EQ(kinds[Cubifier::Corner], 8);
    EXPECT_EQ(kinds[Cubifier::EdgeNode], 12 * 3);
    EXPECT_EQ(kinds[Cubifier::Surface], 6 * 9);
    EXPECT_EQ(kinds[Cubifier::Interior], 27);
    expectWellFormed(c);

    // A linear map: perfect quality, uniform distortion.
    for (const double sj : c.scaledJacobians())
        EXPECT_NEAR(sj, 1.0, 1e-9);
    EXPECT_NEAR(c.maxDistortion(), 1.0 / 64.0, 1e-9); // (1 / 4)^3
    for (const auto& d : c.normalizedDistortions())
        for (const double x : d)
            EXPECT_NEAR(x, 1.0, 1e-9);
    // Each hexahedron is a cube in parametric space: det(J) is constant,
    // its volume over the reference's, so the distortion is 1.
    for (const double d : c.hexDistortions())
        EXPECT_NEAR(d, 1.0, 1e-9);
    // 4 x 4 x 4 equal cubes filling the unit cube.
    for (const double volume : c.parametricVolumes())
        EXPECT_NEAR(volume, 1.0 / 64.0, 1e-9);
}

TEST(Cubifier, EachOfEightBoxesMapsLinearly)
{
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
    {
        cutter.cut(mesh.id(1, 1, 1), a);
        cutter.cut(mesh.id(3, 3, 3), a);
    }
    cutter.computePrimaryRegions();
    ASSERT_EQ(cutter.primaryRegions().size(), 8u);
    for (std::size_t p = 0; p < 8; ++p)
    {
        const Cubifier c(cutter, p);
        EXPECT_EQ(c.invertedCount(), 0);
        // Each region is a 3 x 3 x 3 box: (u, v, w) = (x - x0) / 3.
        Eigen::Vector3d lo = Eigen::Vector3d::Constant(1e9);
        for (std::size_t i = 0; i < c.nodeCount(); ++i)
            lo = lo.cwiseMin(c.nodePosition(static_cast<int>(i)));
        for (std::size_t i = 0; i < c.nodeCount(); ++i)
            EXPECT_LT((c.parametric()[i] - (c.nodePosition(static_cast<int>(i)) - lo) / 3.0).norm(), 1e-6);
        expectWellFormed(c);
    }
}

TEST(Cubifier, BumpedBoxStaysInsideUnitCube)
{
    VoxelMesh mesh(6, 6, 8);
    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 6; ++j)
            for (int i = 0; i < 6; ++i)
                mesh.addVoxel(i, j, k);
    for (int k = 6; k < 8; ++k)
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 2; ++i)
                mesh.addVoxel(i, j, k);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(2, 2, 2));
    cutter.computePrimaryRegions();
    ASSERT_EQ(cutter.primaryRegions().size(), 1u);
    const Cubifier c(cutter, 0);
    expectWellFormed(c);
    EXPECT_EQ(c.jacobians().size(), c.hexes().size());

    ASSERT_EQ(c.scaledJacobians().size(), c.hexes().size());
    ASSERT_EQ(c.distortions().size(), c.hexes().size());
    double largest = -1;
    for (std::size_t h = 0; h < c.hexes().size(); ++h)
    {
        EXPECT_GE(c.scaledJacobians()[h], -1.0 - 1e-12);
        EXPECT_LE(c.scaledJacobians()[h], 1.0 + 1e-12);
        for (const double x : c.distortions()[h])
            largest = std::max(largest, x);
    }
    EXPECT_DOUBLE_EQ(c.maxDistortion(), largest);
    double maxNormalized = -1e9;
    for (const auto& d : c.normalizedDistortions())
        for (const double x : d)
        {
            EXPECT_LE(x, 1.0 + 1e-12);
            maxNormalized = std::max(maxNormalized, x);
        }
    EXPECT_DOUBLE_EQ(maxNormalized, 1.0);
}

TEST(Cubifier, BadIndexThrows)
{
    const VoxelMesh mesh = makeBox(2, 2, 2);
    VoxelMeshCutter cutter(mesh);
    EXPECT_THROW(Cubifier(cutter, 0), std::out_of_range);
}

TEST(Cubifier, ExportParametric)
{
    test::TempDir dir;
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    cutXYZ(cutter, mesh.id(1, 1, 1));
    cutter.computePrimaryRegions();
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);
    const auto files = exportParametric(cubifiers, computeCutHeuristic(cutter, cubifiers), dir.file("out"));
    ASSERT_EQ(files.size(), 1u);
    for (const auto& f : files)
        EXPECT_TRUE(std::filesystem::exists(f)) << f;
    EXPECT_TRUE(std::filesystem::exists(dir.file("out_parametric/out_parametric_0.vtu")));
    EXPECT_FALSE(std::filesystem::exists(dir.file("out_mapping.pvd")));
}

TEST(CutFinder, AxesFollowParametricSeparation)
{
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(2, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);

    const CutCandidate next =
        findCutCandidate(cutter, cubifiers, 0.05, AxisRule::ParametricSeparation);
    ASSERT_GE(next.hex, 0);
    // The node is a cube corner; the worst hexahedron and the cluster are inside.
    for (int a = 0; a < 3; ++a)
    {
        EXPECT_TRUE(next.nodeUvw[a] == 0.0 || next.nodeUvw[a] == 1.0);
        EXPECT_GT(next.worstUvw[a], 0.0);
        EXPECT_LT(next.worstUvw[a], 1.0);
        EXPECT_GT(next.clusterUvw[a], 0.0);
        EXPECT_LT(next.clusterUvw[a], 1.0);
    }
    // Axes by decreasing separation between the cluster and the node.
    const Eigen::Vector3d delta = (next.nodeUvw - next.clusterUvw).cwiseAbs();
    ASSERT_FALSE(next.axes.empty());
    for (std::size_t i = 0; i + 1 < next.axes.size(); ++i)
        EXPECT_GE(delta[static_cast<int>(next.axes[i])], delta[static_cast<int>(next.axes[i + 1])]);
    for (const Axis a : next.axes)
        EXPECT_TRUE(cutter.canCut(next.axisSeeds[axisIndex(a)], a));
}

TEST(CutFinder, AxesFollowReach)
{
    // A 12 x 6 x 6 box cut once on each axis: the center voxel can walk
    // furthest along X.
    const VoxelMesh mesh = makeBox(12, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(5, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);

    const CutCandidate next = findCutCandidate(cutter, cubifiers, 0.05, AxisRule::MaxReach);
    ASSERT_GE(next.hex, 0);
    // Each walk stops at a cut face or the box's side.
    const Index3 p = mesh.position(next.worst);
    for (const Axis axis : allAxes)
    {
        const int a = axisIndex(axis);
        const Index3 cut = mesh.position(v);
        const int minusEnd = p[a] > cut[a] ? static_cast<int>(cut[a]) + 1 : 0;
        const int plusEnd = p[a] > cut[a] ? static_cast<int>(mesh.dims()[a]) - 1 : static_cast<int>(cut[a]);
        EXPECT_EQ(next.steps[sideIndex(axis, -1)], p[a] - minusEnd) << axisName(axis);
        EXPECT_EQ(next.steps[sideIndex(axis, +1)], plusEnd - p[a]) << axisName(axis);
        EXPECT_EQ(next.maxReach[a], std::max(next.steps[2 * a], next.steps[2 * a + 1]));
    }
    ASSERT_FALSE(next.axes.empty());
    for (std::size_t i = 0; i + 1 < next.axes.size(); ++i)
        EXPECT_GE(next.maxReach[static_cast<int>(next.axes[i])], next.maxReach[static_cast<int>(next.axes[i + 1])]);
    for (const Axis a : next.axes)
        EXPECT_TRUE(cutter.canCut(next.axisSeeds[axisIndex(a)], a));
}

TEST(CutFinder, AxesFollowSpan)
{
    const VoxelMesh mesh = makeBox(12, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(5, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);

    const CutCandidate next = findCutCandidate(cutter, cubifiers, 0.05, AxisRule::SumReach);
    ASSERT_GE(next.hex, 0);
    for (int a = 0; a < 3; ++a)
    {
        {
            const int minus = next.steps[2 * a], plus = next.steps[2 * a + 1];
            EXPECT_EQ(next.sumReach[a], minus == 0 || plus == 0 ? 0 : minus + plus);
        }
    }
    ASSERT_FALSE(next.axes.empty());
    for (std::size_t i = 0; i + 1 < next.axes.size(); ++i)
        EXPECT_GE(next.sumReach[static_cast<int>(next.axes[i])],
                  next.sumReach[static_cast<int>(next.axes[i + 1])]);
}

TEST(CutFinder, AxesFollowDistortion)
{
    // A 12 x 6 x 6 box: its primary region maps 12 voxels along X but only 6
    // along Y and Z onto the unit cube, so X is the most squeezed axis.
    const VoxelMesh mesh = makeBox(12, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(5, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);

    const CutCandidate next = findCutCandidate(cutter, cubifiers, 0.05, AxisRule::Distortion);
    ASSERT_GE(next.hex, 0);
    // Linear map: d(u, v, w) / dx = diag(1/12, 1/6, 1/6).
    EXPECT_NEAR(next.stretch.x(), 1.0 / 12.0, 1e-6);
    EXPECT_NEAR(next.stretch.y(), 1.0 / 6.0, 1e-6);
    EXPECT_NEAR(next.stretch.z(), 1.0 / 6.0, 1e-6);
    ASSERT_FALSE(next.axes.empty());
    if (next.axisSeeds[axisIndex(Axis::X)] != EMPTY_VOXEL)
        EXPECT_EQ(next.axes.front(), Axis::X);
    for (std::size_t i = 0; i + 1 < next.axes.size(); ++i)
        EXPECT_LE(next.stretch[static_cast<int>(next.axes[i])],
                  next.stretch[static_cast<int>(next.axes[i + 1])]);
}

TEST(CutFinder, AxesFollowDistanceToCubeCenter)
{
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(2, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);

    const CutCandidate next =
        findCutCandidate(cutter, cubifiers, 0.05, AxisRule::CenterDistance);
    ASSERT_GE(next.hex, 0);
    ASSERT_FALSE(next.axes.empty());
    const Eigen::Vector3d offCenter = (next.worstUvw.array() - 0.5).abs().matrix();
    for (std::size_t i = 0; i + 1 < next.axes.size(); ++i)
        EXPECT_GE(offCenter[static_cast<int>(next.axes[i])],
                  offCenter[static_cast<int>(next.axes[i + 1])]);
}

TEST(CutFinder, AxesFollowClusterThinnestSide)
{
    const VoxelMesh mesh = makeBox(6, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(2, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);

    const CutCandidate next = findCutCandidate(cutter, cubifiers, 0.05, AxisRule::ClusterThinnest);
    ASSERT_GE(next.hex, 0);
    // The bounding box holds the cluster.
    Index3 lo = Index3::Constant(100), hi = Index3::Constant(-1);
    for (const VoxelId c : next.cluster)
    {
        lo = lo.min(mesh.position(c));
        hi = hi.max(mesh.position(c));
    }
    EXPECT_TRUE((next.clusterSize == hi - lo + 1).all());
    ASSERT_FALSE(next.axes.empty());
    for (std::size_t i = 0; i + 1 < next.axes.size(); ++i)
        EXPECT_LE(next.clusterSize[static_cast<int>(next.axes[i])],
                  next.clusterSize[static_cast<int>(next.axes[i + 1])]);
}

TEST(CutFinder, ClusterAndQuantileStayInOnePrimaryRegion)
{
    // Two primary regions side by side along X.
    const VoxelMesh mesh = makeBox(12, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(3, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    cutter.cutValid(mesh.id(7, 2, 2), Axis::X);
    ASSERT_EQ(cutter.primaryRegions().size(), 2u);
    std::vector<Cubifier> cubifiers;
    for (std::size_t p = 0; p < cutter.primaryRegions().size(); ++p)
        cubifiers.emplace_back(cutter, p);

    constexpr double quantile = 0.2;
    const CutCandidate next = findCutCandidate(cutter, cubifiers, quantile, AxisRule::ClusterThinnest);
    ASSERT_GE(next.hex, 0);

    // The region holding the lowest heuristic, and its own quantile.
    std::size_t lowestRegion = 0;
    double lowest = std::numeric_limits<double>::infinity();
    for (std::size_t c = 0; c < cubifiers.size(); ++c)
        for (const double h : cubifiers[c].cutHeuristic())
            if (h < lowest)
            {
                lowest = h;
                lowestRegion = c;
            }
    EXPECT_EQ(next.cubifier, lowestRegion);
    std::vector<double> values;
    for (const double h : cubifiers[lowestRegion].cutHeuristic())
        if (std::isfinite(h))
            values.push_back(h);
    std::sort(values.begin(), values.end());
    EXPECT_EQ(next.threshold,
              values[static_cast<std::size_t>(std::floor(quantile * static_cast<double>(values.size() - 1)))]);

    // Every voxel of the cluster is a hexahedron of that region.
    const auto& regionVoxels = cubifiers[lowestRegion].hexVoxels();
    const std::set<VoxelId> inRegion(regionVoxels.begin(), regionVoxels.end());
    ASSERT_FALSE(next.cluster.empty());
    for (const VoxelId c : next.cluster)
        EXPECT_TRUE(inRegion.count(c)) << "voxel " << c << " is outside the cluster's primary region";
}

TEST(CutFinder, SeedIsTheBarycenterVoxel)
{
    const VoxelMesh mesh = makeBox(12, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(3, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);

    const CutCandidate next = findCutCandidate(cutter, cubifiers, 0.05, AxisRule::ClusterThinnest);
    ASSERT_GE(next.hex, 0);
    EXPECT_EQ(next.seed, mesh.voxelAt(mesh.worldToCell(next.barycenter)));
    for (const Axis axis : allAxes)
    {
        const VoxelId axisSeed = next.axisSeeds[static_cast<std::size_t>(axisIndex(axis))];
        const bool offered = std::find(next.axes.begin(), next.axes.end(), axis) != next.axes.end();
        EXPECT_EQ(offered, axisSeed != EMPTY_VOXEL) << axisName(axis);
        if (axisSeed == EMPTY_VOXEL)
            continue;
        EXPECT_TRUE(cutter.canCut(axisSeed, axis)) << axisName(axis);
        // At the seed itself when allowed there, otherwise on the surface.
        if (cutter.canCut(next.seed, axis))
            EXPECT_EQ(axisSeed, next.seed) << axisName(axis);
        else
            EXPECT_LT(mesh.neighbours(axisSeed).size(), 6u) << axisName(axis);
    }
}

TEST(CutFinder, FourDualSideGrowsUntilOneSideOfTheBox)
{
    const VoxelMesh mesh = makeBox(12, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(3, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);

    const CutCandidate next = findCutCandidate(cutter, cubifiers); // FourDualSide
    ASSERT_GE(next.hex, 0);
    ASSERT_FALSE(next.cluster.empty());

    // Box corner of each voxel of the cluster, and the sides they complete.
    const auto& duals = cutter.primaryRegions()[0].duals;
    auto cornerOf = [&](VoxelId id) {
        for (int c = 0; c < 8; ++c)
            if (duals[static_cast<std::size_t>(c)] == &cutter.dualRegionOf(id))
                return c;
        return -1;
    };
    auto completeAxis = [](unsigned touched) {
        for (int axis = 0; axis < 3; ++axis)
            for (const unsigned side : {0u, 1u})
            {
                bool complete = true;
                for (int c = 0; c < 8; ++c)
                    if (((static_cast<unsigned>(c) >> axis) & 1u) == side && !(touched & (1u << c)))
                        complete = false;
                if (complete)
                    return axis;
            }
        return -1;
    };
    unsigned touched = 0, beforeLast = 0;
    double highest = -std::numeric_limits<double>::infinity();
    const std::vector<double> heuristic = cubifiers[0].cutHeuristic();
    std::unordered_map<VoxelId, double> heuristicOf;
    for (std::size_t h = 0; h < heuristic.size(); ++h)
        heuristicOf[cubifiers[0].hexVoxels()[h]] = heuristic[h];
    for (std::size_t i = 0; i < next.cluster.size(); ++i)
    {
        const int c = cornerOf(next.cluster[i]);
        if (i + 1 < next.cluster.size() && c >= 0)
            beforeLast |= 1u << c;
        if (c >= 0)
            touched |= 1u << c;
        highest = std::max(highest, heuristicOf.at(next.cluster[i]));
    }
    // It stops at the first voxel completing a side, and offers only the
    // axis normal to it.
    const int axis = completeAxis(touched);
    ASSERT_GE(axis, 0);
    EXPECT_EQ(completeAxis(beforeLast), -1);
    EXPECT_EQ(next.threshold, highest);
    ASSERT_LE(next.axes.size(), 1u);
    if (!next.axes.empty())
        EXPECT_EQ(axisIndex(next.axes.front()), axis);

    // Face-connected.
    const std::set<VoxelId> inCluster(next.cluster.begin(), next.cluster.end());
    std::set<VoxelId> reached{next.cluster.front()};
    std::vector<VoxelId> pending{next.cluster.front()};
    while (!pending.empty())
    {
        const VoxelId p = pending.back();
        pending.pop_back();
        for (const VoxelId n : mesh.neighbours(p))
            if (inCluster.count(n) && reached.insert(n).second)
                pending.push_back(n);
    }
    EXPECT_EQ(reached.size(), inCluster.size());
}

TEST(CutFinder, FourDualSideRegrowsTooSmallClusters)
{
    const VoxelMesh mesh = makeBox(12, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(3, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    std::vector<Cubifier> cubifiers;
    cubifiers.emplace_back(cutter, 0);
    const double regionVoxels = static_cast<double>(cutter.primaryRegions()[0].region->size());

    // Without a minimum: grown from the lowest heuristic.
    const CutCandidate any = findCutCandidate(cutter, cubifiers, 0.01, AxisRule::FourDualSide, 0.0);
    ASSERT_FALSE(any.cluster.empty());
    // With a minimum above it: grown again from other voxels, until one is
    // large enough, or the largest of them.
    const double share = (static_cast<double>(any.cluster.size()) + 1.0) / regionVoxels;
    const CutCandidate large =
        findCutCandidate(cutter, cubifiers, 0.01, AxisRule::FourDualSide, share);
    ASSERT_FALSE(large.cluster.empty());
    EXPECT_GE(large.cluster.size(), any.cluster.size());

    EXPECT_THROW(findCutCandidate(cutter, cubifiers, 0.01, AxisRule::FourDualSide, -0.1),
                 std::invalid_argument);
    EXPECT_THROW(findCutCandidate(cutter, cubifiers, 0.01, AxisRule::FourDualSide, 1.5),
                 std::invalid_argument);
}
