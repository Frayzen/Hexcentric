#include "TestUtils.hpp"
#include "VoxelMeshLoader.hpp"

using test::TempDir;
using test::writeTetBlock;

TEST(Loader, UnitCubeFillsWholeGrid)
{
    TempDir dir;
    writeTetBlock(dir.file("cube.vtk"), 1, 1, 1);
    const VoxelMesh mesh = loadTetMesh(dir.file("cube.vtk"), 4);
    EXPECT_EQ(mesh.nx(), 4);
    EXPECT_EQ(mesh.ny(), 4);
    EXPECT_EQ(mesh.nz(), 4);
    EXPECT_EQ(mesh.voxelCount(), 64);
    EXPECT_NEAR(mesh.voxelSize().x(), 0.25, 1e-12);
    EXPECT_TRUE(mesh.voxelSize().isApprox(Eigen::Vector3d::Constant(0.25)));
    EXPECT_TRUE(mesh.origin().isZero());
}

TEST(Loader, ShortestAxisGetsMinVoxels)
{
    TempDir dir;
    writeTetBlock(dir.file("block.vtk"), 2, 1, 3);
    const VoxelMesh mesh = loadTetMesh(dir.file("block.vtk"), 5);
    EXPECT_EQ(mesh.ny(), 5); // shortest axis
    EXPECT_EQ(mesh.nx(), 10);
    EXPECT_EQ(mesh.nz(), 15);
    EXPECT_EQ(mesh.voxelCount(), 10 * 5 * 15);
}

TEST(Loader, SingleTetrahedronVolume)
{
    TempDir dir;
    {
        std::ofstream out(dir.file("tet.vtk"));
        out << "# vtk DataFile Version 3.0\ntet\nASCII\nDATASET UNSTRUCTURED_GRID\n"
               "POINTS 4 double\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n"
               "CELLS 1 5\n4 0 1 2 3\nCELL_TYPES 1\n10\n";
    }
    const VoxelMesh mesh = loadTetMesh(dir.file("tet.vtk"), 32);
    const double expected = 32.0 * 32.0 * 32.0 / 6.0;
    EXPECT_NEAR(mesh.voxelCount(), expected, expected * 0.05);
}

TEST(Loader, IgnoresSurfaceCells)
{
    TempDir dir;
    writeTetBlock(dir.file("cube.vtk"), 1, 1, 1, /*withTriangles=*/true);
    EXPECT_EQ(loadTetMesh(dir.file("cube.vtk"), 2).voxelCount(), 8);
}

TEST(Loader, Errors)
{
    TempDir dir;
    EXPECT_THROW(loadTetMesh(dir.file("missing.vtk"), 4), std::runtime_error);
    writeTetBlock(dir.file("cube.vtk"), 1, 1, 1);
    EXPECT_THROW(loadTetMesh(dir.file("cube.vtk"), 0), std::invalid_argument);
    {
        std::ofstream out(dir.file("garbage.vtk"));
        out << "not a vtk file\n";
    }
    EXPECT_THROW(loadTetMesh(dir.file("garbage.vtk"), 4), std::runtime_error);
}
