// Runs the whole pipeline on every tetrahedral mesh in HEXCENTRIC_MESH_DIR
// (.vtk / .vtu), at a coarse resolution so each test stays fast. Meshes are
// listed when the tests are discovered, so new files are picked up by the
// next CTest run.

#include "BoundaryDistance.hpp"
#include "Cubifier.hpp"
#include "Export.hpp"
#include "TestUtils.hpp"
#include "VoxelMeshLoader.hpp"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <limits>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using test::dualInvariants;
using test::primaryInvariants;
using test::TempDir;

namespace
{

/// Voxels on the shortest axis: coarse, to keep every test fast.
constexpr int kResolution = 12;

std::vector<std::string> meshFiles()
{
    std::vector<std::string> files;
    const fs::path dir(HEXCENTRIC_MESH_DIR);
    if (!fs::is_directory(dir))
        return files;
    for (const auto& entry : fs::directory_iterator(dir))
    {
        const std::string ext = entry.path().extension().string();
        if (entry.is_regular_file() && (ext == ".vtk" || ext == ".vtu"))
            files.push_back(entry.path().string());
    }
    std::sort(files.begin(), files.end());
    return files;
}

/// Test name for a mesh: its file name, alphanumeric only.
std::string testName(const ::testing::TestParamInfo<std::string>& info)
{
    std::string name = fs::path(info.param).filename().string();
    for (char& c : name)
        if (!std::isalnum(static_cast<unsigned char>(c)))
            c = '_';
    return name;
}

/// Cuts through the center of the largest filled box (largestBoxCenter) along each axis. Failed cuts must leave the
/// cutter unchanged; returns how many succeeded.
int centralCuts(VoxelMeshCutter& cutter)
{
    // Same first cut as the executable.
    const VoxelId center = largestBoxCenter(cutter.mesh());
    int done = 0;
    for (const Axis axis : {Axis::X, Axis::Y, Axis::Z})
    {
        const auto before = cutter.dualRegions().size();
        try
        {
            cutter.cut(center, axis);
            ++done;
        }
        catch (const CutError&)
        {
            EXPECT_EQ(cutter.dualRegions().size(), before) << "a failed cut changed the cutter";
        }
        EXPECT_TRUE(dualInvariants(cutter));
    }
    return done;
}

class MeshTest : public ::testing::TestWithParam<std::string>
{
};

} // namespace

TEST_P(MeshTest, Loads)
{
    const VoxelMesh mesh = loadTetMesh(GetParam(), kResolution);
    EXPECT_GT(mesh.voxelCount(), 0);
    EXPECT_EQ(mesh.dims().minCoeff(), kResolution);
    EXPECT_TRUE((mesh.voxelSize().array() > 0).all());
    for (VoxelId id = 0; id < mesh.voxelCount(); ++id)
        ASSERT_EQ(mesh.id(mesh.position(id)), id);
}

TEST_P(MeshTest, Cuts)
{
    const VoxelMesh mesh = loadTetMesh(GetParam(), kResolution);
    VoxelMeshCutter cutter(mesh);
    const int done = centralCuts(cutter);
    EXPECT_EQ(cutter.cutCount(), done);
    EXPECT_GE(cutter.dualRegions().size(), static_cast<std::size_t>(done + 1));

    // Every dual region's skin is closed.
    for (MeshRegion* d : cutter.dualRegions())
        EXPECT_LT(test::areaSum(d->boundaries()).norm(), 1e-9);
}

TEST_P(MeshTest, PrimaryRegions)
{
    const VoxelMesh mesh = loadTetMesh(GetParam(), kResolution);
    VoxelMeshCutter cutter(mesh);
    centralCuts(cutter);
    try
    {
        cutter.computePrimaryRegions();
    }
    catch (const PrimaryRegionError& e)
    {
        // Allowed for arbitrary cuts, but nothing may have changed.
        EXPECT_TRUE(cutter.primaryRegions().empty());
        GTEST_SKIP() << "primary regions not computable with central cuts: " << e.what();
    }
    EXPECT_TRUE(primaryInvariants(cutter));
}

TEST_P(MeshTest, Exports)
{
    const VoxelMesh mesh = loadTetMesh(GetParam(), kResolution);
    VoxelMeshCutter cutter(mesh);
    centralCuts(cutter);
    try
    {
        cutter.computePrimaryRegions();
    }
    catch (const PrimaryRegionError&)
    {
        // Export must still work.
    }
    TempDir dir;
    for (const std::string& file : exportAll(cutter, dir.file("out")))
        EXPECT_TRUE(fs::exists(file)) << file;
}

TEST_P(MeshTest, Cubifies)
{
    const VoxelMesh mesh = loadTetMesh(GetParam(), kResolution);
    VoxelMeshCutter cutter(mesh);
    centralCuts(cutter);
    try
    {
        cutter.computePrimaryRegions();
    }
    catch (const PrimaryRegionError& e)
    {
        GTEST_SKIP() << "no primary regions: " << e.what();
    }
    if (cutter.primaryRegions().empty())
        GTEST_SKIP() << "no primary regions with central cuts";

    std::vector<Cubifier> cubifiers;
    for (std::size_t p = 0; p < cutter.primaryRegions().size(); ++p)
    {
        cubifiers.emplace_back(cutter, p);
        const Cubifier& c = cubifiers.back();
        for (const auto& uvw : c.parametric())
        {
            ASSERT_TRUE(uvw.allFinite());
            EXPECT_GE(uvw.minCoeff(), -1e-6);
            EXPECT_LE(uvw.maxCoeff(), 1 + 1e-6);
        }
        RecordProperty("inverted_" + std::to_string(p), c.invertedCount());
        RecordProperty("conflicts_" + std::to_string(p), c.conflicts());
    }
    TempDir dir;
    for (const std::string& file : exportParametric(cubifiers, computeCutHeuristic(cutter, cubifiers), dir.file("out")))
        EXPECT_TRUE(fs::exists(file)) << file;
}

INSTANTIATE_TEST_SUITE_P(Meshes, MeshTest, ::testing::ValuesIn(meshFiles()), testName);
// No meshes yet is fine.
GTEST_ALLOW_UNINSTANTIATED_PARAMETERIZED_TEST(MeshTest);
