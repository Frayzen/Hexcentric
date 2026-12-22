#include <algorithm>
#include "BoundaryDistance.hpp"
#include "Cubifier.hpp"
#include "CutPlanner.hpp"
#include "TestUtils.hpp"

#include <array>
#include <cmath>
#include <cstdlib>
#include <set>
#include <vector>

using test::Index3;
using test::makeBox;

namespace
{

/// A box cut along X, Y and Z through its largest-box center, with its cubifiers.
struct CutBox
{
    VoxelMesh mesh;
    VoxelMeshCutter cutter;
    std::vector<Cubifier> cubifiers;

    explicit CutBox(VoxelMesh m) : mesh(std::move(m)), cutter(mesh)
    {
        const VoxelId v = largestBoxCenter(mesh);
        cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
        for (std::size_t p = 0; p < cutter.primaryRegions().size(); ++p)
            cubifiers.emplace_back(cutter, p);
    }
};

} // namespace

TEST(LargestFilledBox, WholeBox)
{
    const VoxelMesh mesh = makeBox(4, 3, 2);
    const CellBox box = largestFilledBox(mesh);
    EXPECT_TRUE((box.lo == Index3(0, 0, 0)).all());
    EXPECT_TRUE((box.hi == Index3(4, 3, 2)).all());
    EXPECT_EQ(box.volume(), 24);
}

TEST(LargestFilledBox, AvoidsHolesAndPicksTheLargest)
{
    // A 6 x 4 x 4 block with a column missing at x = 2: the largest box is
    // the 3 x 4 x 4 part beyond it.
    VoxelMesh mesh(6, 4, 4);
    for (int k = 0; k < 4; ++k)
        for (int j = 0; j < 4; ++j)
            for (int i = 0; i < 6; ++i)
                if (!(i == 2 && j == 1))
                    mesh.addVoxel(i, j, k);
    const CellBox box = largestFilledBox(mesh);
    EXPECT_EQ(box.volume(), 48); // the full-width slab j in [2, 4): 6 x 2 x 4
    for (Index3::Scalar k = box.lo[2]; k < box.hi[2]; ++k)
        for (Index3::Scalar j = box.lo[1]; j < box.hi[1]; ++j)
            for (Index3::Scalar i = box.lo[0]; i < box.hi[0]; ++i)
                EXPECT_FALSE(mesh.isEmpty(i, j, k));
}

TEST(LargestFilledBox, LShape)
{
    // An L: a 5 x 1 x 1 bar and a 1 x 1 x 3 post on its first voxel.
    VoxelMesh mesh(5, 1, 4);
    for (int i = 0; i < 5; ++i)
        mesh.addVoxel(i, 0, 0);
    for (int k = 1; k < 4; ++k)
        mesh.addVoxel(0, 0, k);
    const CellBox box = largestFilledBox(mesh);
    EXPECT_TRUE((box.lo == Index3(0, 0, 0)).all());
    EXPECT_TRUE((box.hi == Index3(5, 1, 1)).all());
    EXPECT_EQ(largestBoxCenter(mesh), mesh.id(2, 0, 0));
}

TEST(LargestFilledBox, CenterSplitsTheBoxInHalves)
{
    EXPECT_EQ(largestBoxCenter(makeBox(5, 3, 3)), makeBox(5, 3, 3).id(2, 1, 1));
    // Even sizes: the cut after the center voxel splits 2 | 2.
    EXPECT_EQ(largestBoxCenter(makeBox(4, 4, 4)), makeBox(4, 4, 4).id(1, 1, 1));
    EXPECT_EQ(largestFilledBox(VoxelMesh(2, 2, 2)).volume(), 0);
    EXPECT_EQ(largestBoxCenter(VoxelMesh(2, 2, 2)), EMPTY_VOXEL);
}

TEST(CutHeuristic, BoundaryIsOne)
{
    const CutBox box(makeBox(6, 6, 6));
    ASSERT_EQ(box.cubifiers.size(), 1u);
    const CutHeuristic h = computeCutHeuristic(box.cutter, box.cubifiers);
    const VoxelMesh& mesh = box.mesh;
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    {
        EXPECT_EQ(h.primary[v], 0);
        ASSERT_FALSE(std::isnan(h.scaledJacobian[v]));
        const bool boundary = mesh.neighbours(v).size() < 6;
        if (boundary)
            EXPECT_DOUBLE_EQ(h.cutHeuristic[v], h.parametricVolume[v]);
    }

    // Every metric is the one of the voxel's hexahedron, but the scaled
    // Jacobian and the normalized distortion are 1 on the boundary, and the
    // heuristic is their mean times the parametric volume.
    const Cubifier& cubifier = box.cubifiers[0];
    for (std::size_t hex = 0; hex < cubifier.hexes().size(); ++hex)
    {
        const VoxelId v = cubifier.hexVoxels()[hex];
        const bool boundary = mesh.neighbours(v).size() < 6;
        EXPECT_EQ(h.jacobian[v], cubifier.jacobians()[hex]);
        EXPECT_EQ(h.scaledJacobian[v], boundary ? 1.0 : cubifier.scaledJacobians()[hex]);
        EXPECT_EQ(h.normalizedDistortion[v], boundary ? 1.0 : cubifier.hexDistortions()[hex]);
        EXPECT_EQ(h.parametricVolume[v], cubifier.parametricVolumes()[hex]);
        EXPECT_DOUBLE_EQ(h.cutHeuristic[v], h.parametricVolume[v] *
                                                (h.scaledJacobian[v] + h.normalizedDistortion[v]) / 2.0);
    }
}

TEST(CutHeuristic, RegionBoundariesAreOne)
{
    // Two primary regions: voxels next to the other region are on a boundary.
    const VoxelMesh mesh = makeBox(12, 6, 6);
    VoxelMeshCutter cutter(mesh);
    const VoxelId v = mesh.id(2, 2, 2);
    cutter.cutValid({{v, Axis::X}, {v, Axis::Y}, {v, Axis::Z}});
    cutter.cutValid(mesh.id(7, 2, 2), Axis::X);
    ASSERT_EQ(cutter.primaryRegions().size(), 2u);
    std::vector<Cubifier> cubifiers;
    for (std::size_t p = 0; p < 2; ++p)
        cubifiers.emplace_back(cutter, p);
    const CutHeuristic h = computeCutHeuristic(cutter, cubifiers);
    int acrossRegions = 0;
    for (VoxelId id = 0; id < mesh.voxelCount(); ++id)
        mesh.forEachNeighbour(id, [&](VoxelId n) {
            if (h.primary[n] != h.primary[id])
            {
                ++acrossRegions;
                EXPECT_EQ(h.scaledJacobian[id], 1.0);
                EXPECT_EQ(h.normalizedDistortion[id], 1.0);
            }
        });
    EXPECT_GT(acrossRegions, 0);
}

TEST(CutPlanner, SmoothedHeuristicIsTheMeanOverTheVoxelAndItsNeighbours)
{
    const CutBox box(makeBox(12, 8, 6));
    const CutHeuristic h = computeCutHeuristic(box.cutter, box.cubifiers);
    const VoxelMesh& mesh = box.mesh;
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
    {
        if (std::isnan(h.cutHeuristic[v]))
        {
            EXPECT_TRUE(std::isnan(h.smoothedHeuristic[v]));
            continue;
        }
        double sum = h.cutHeuristic[v];
        int count = 1;
        mesh.forEachNeighbour(v, [&](VoxelId n) {
            if (!std::isnan(h.cutHeuristic[n]))
            {
                sum += h.cutHeuristic[n];
                ++count;
            }
        });
        EXPECT_NEAR(h.smoothedHeuristic[v], sum / count, 1e-12);
    }
}

TEST(CutPlanner, GrowsToASecondDualRegionAndCutsAtTheProjection)
{
    const CutBox box(makeBox(12, 8, 6));
    const CutHeuristic h = computeCutHeuristic(box.cutter, box.cubifiers);
    const CutPlan plan = planNextCut(box.cutter, h);
    const VoxelMesh& mesh = box.mesh;
    const VoxelMeshCutter& cutter = box.cutter;
    ASSERT_NE(plan.start, EMPTY_VOXEL);

    // The start is the lowest smoothed value.
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
        EXPECT_GE(h.smoothedHeuristic[v], h.smoothedHeuristic[plan.start]);

    // Grown from the start, always next to the cluster before it; every
    // voxel but the last in the start's dual region, the last in another.
    ASSERT_GE(plan.cluster.size(), 2u);
    EXPECT_EQ(plan.cluster.front(), plan.start);
    EXPECT_EQ(plan.startDual, &cutter.dualRegionOf(plan.start));
    ASSERT_NE(plan.otherDual, nullptr);
    EXPECT_NE(plan.otherDual, plan.startDual);
    EXPECT_EQ(&cutter.dualRegionOf(plan.cluster.back()), plan.otherDual);
    for (std::size_t i = 0; i + 1 < plan.cluster.size(); ++i)
        EXPECT_EQ(&cutter.dualRegionOf(plan.cluster[i]), plan.startDual) << i;
    for (std::size_t i = 1; i < plan.cluster.size(); ++i)
    {
        bool touches = false;
        for (std::size_t j = 0; j < i; ++j)
            for (const VoxelId n : mesh.neighbours(plan.cluster[i]))
                touches |= n == plan.cluster[j];
        EXPECT_TRUE(touches) << "voxel " << i << " is not next to the cluster before it";
    }

    // The bounding box.
    const auto [lo, hi] = mesh.bounds(plan.cluster);
    EXPECT_TRUE((plan.lo == lo).all());
    EXPECT_TRUE((plan.hi == hi).all());

    // All three axes, in X, Y, Z order.
    EXPECT_EQ(plan.axes, (std::vector<Axis>{Axis::X, Axis::Y, Axis::Z}));
    const int n = axisIndex(plan.separatingAxis);
    const double onGrid = (plan.projection[n] - mesh.origin()[n]) / mesh.voxelSize()[n];
    EXPECT_NEAR(onGrid, std::round(onGrid), 1e-9); // on the separating plane

    // The projection is the nearest center of a face between the two duals.
    double nearest = 1e18;
    for (const VoxelId v : plan.startDual->voxels())
        for (const Axis axis : allAxes)
            for (const int dir : {-1, 1})
            {
                const VoxelId n = mesh.neighbour(v, axis, dir);
                if (n != EMPTY_VOXEL && &cutter.dualRegionOf(n) == plan.otherDual)
                    nearest = std::min(nearest, ((mesh.voxelCenter(v) + mesh.voxelCenter(n)) / 2.0 -
                                                 plan.barycenter)
                                                    .squaredNorm());
            }
    EXPECT_NEAR((plan.projection - plan.barycenter).squaredNorm(), nearest, 1e-9);

    // Per axis, in that order: the side whose boundary is furthest from the
    // projection, and a cut on a link of that walk, half a voxel at most from
    // halfway.
    ASSERT_FALSE(plan.cuts.empty());
    std::size_t next = 0;
    for (const auto& axisCut : plan.cuts)
    {
        while (next < plan.axes.size() && plan.axes[next] != axisCut.axis)
            ++next;
        ASSERT_LT(next, plan.axes.size()) << "cuts not in the order of the axes";
        ++next;
        const Axis axis = axisCut.axis;
        const int a = axisIndex(axis);
        const VoxelId seed = axisCut.halfway.seed;
        EXPECT_EQ(axisCut.halfway.axis, axis);
        EXPECT_TRUE(cutter.isLinked(seed, axis, +1));
        EXPECT_EQ(axisCut.allowed, cutter.canCut(seed, axis));
        EXPECT_GT(axisCut.reach, 0);

        const double at = (plan.projection[a] - mesh.origin()[a]) / mesh.voxelSize()[a];
        const double boundary = (axisCut.boundary[a] - mesh.origin()[a]) / mesh.voxelSize()[a];
        EXPECT_NEAR(boundary, std::round(boundary), 1e-9); // on a grid plane
        EXPECT_EQ(boundary > at ? 1 : -1, axisCut.direction);
        const double plane = static_cast<double>(mesh.position(seed)[a] + 1);
        if (axisCut.reach > 1)
            EXPECT_LE(std::abs(plane - (at + boundary) / 2.0), 0.5 + 1e-9);
        // The cut lies between the projection and the boundary.
        EXPECT_LT((plane - at) * (boundary - at), (boundary - at) * (boundary - at) + 1e-9);
        EXPECT_GT((plane - at) * axisCut.direction, -1e-9);
    }
}

TEST(CutPlanner, NoHeuristicNoPlan)
{
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    const CutHeuristic h = computeCutHeuristic(cutter, {});
    const CutPlan plan = planNextCut(cutter, h);
    EXPECT_EQ(plan.start, EMPTY_VOXEL);
    EXPECT_TRUE(plan.cuts.empty());
}

TEST(CutPlanner, AverageScaledJacobianOverVoxelsWithAHexahedron)
{
    const CutBox box(makeBox(6, 6, 6));
    const CutHeuristic h = computeCutHeuristic(box.cutter, box.cubifiers);
    double sum = 0.0;
    int count = 0;
    for (const double value : h.scaledJacobian)
        if (!std::isnan(value))
        {
            sum += value;
            ++count;
        }
    ASSERT_GT(count, 0);
    EXPECT_DOUBLE_EQ(averageScaledJacobian(h), sum / count);
}

TEST(VoxelMeshCutter, TryCutsInspectsThenRestores)
{
    CutBox box(makeBox(8, 6, 6));
    VoxelMeshCutter& cutter = box.cutter;
    const int cuts = cutter.cutCount();
    const std::size_t duals = cutter.dualRegions().size();
    const std::size_t primaries = cutter.primaryRegions().size();
    const VoxelField<std::int32_t> before = cutter.dualRegionField();

    const VoxelId seed = box.mesh.id(5, 2, 2);
    std::size_t primariesDuring = 0;
    cutter.tryCuts({{seed, Axis::X}}, [&] { primariesDuring = cutter.primaryRegions().size(); });
    EXPECT_GT(primariesDuring, primaries);

    EXPECT_EQ(cutter.cutCount(), cuts);
    EXPECT_EQ(cutter.dualRegions().size(), duals);
    EXPECT_EQ(cutter.primaryRegions().size(), primaries);
    const VoxelField<std::int32_t> after = cutter.dualRegionField();
    for (VoxelId v = 0; v < box.mesh.voxelCount(); ++v)
        EXPECT_EQ(after(box.mesh.position(v)), before(box.mesh.position(v)));

    // An invalid cut throws and leaves the cutter as it was too.
    EXPECT_THROW(cutter.tryCuts({{seed, Axis::X}, {seed, Axis::X}}, [] {}), CutError);
    EXPECT_EQ(cutter.cutCount(), cuts);
    EXPECT_EQ(cutter.primaryRegions().size(), primaries);
}
