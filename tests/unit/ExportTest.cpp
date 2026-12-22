#include "Export.hpp"
#include "MeshExporter.hpp"
#include "TestUtils.hpp"
#include "VoxelExporter.hpp"

#include <vtkCellData.h>
#include <vtkNew.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridReader.h>

#include <filesystem>

using test::makeBox;
using test::TempDir;

namespace
{

vtkSmartPointer<vtkUnstructuredGrid> readVtu(const std::string& path)
{
    vtkNew<vtkXMLUnstructuredGridReader> reader;
    reader->SetFileName(path.c_str());
    reader->Update();
    return reader->GetOutput();
}

/// Number of DataSet entries in a .pvd file.
int pvdParts(const std::string& path)
{
    std::ifstream in(path);
    std::string line;
    int parts = 0;
    while (std::getline(in, line))
        parts += line.find("<DataSet") != std::string::npos;
    return parts;
}

} // namespace

TEST(Export, VoxelExporterWritesHexahedraAndFields)
{
    TempDir dir;
    VoxelMesh mesh = makeBox(3, 2, 1);
    mesh.removeVoxel(2, 1, 0); // a corner voxel: grid corners (3, 2, *) become unused
    VoxelField<double> field(mesh, 2.5);
    VoxelExporter(mesh).addField("value", field).write(dir.file("v.vtu"));

    const auto grid = readVtu(dir.file("v.vtu"));
    EXPECT_EQ(grid->GetNumberOfCells(), 5);
    EXPECT_EQ(grid->GetNumberOfPoints(), 4 * 3 * 2 - 2); // shared corners of the 5 voxels
    EXPECT_EQ(grid->GetCellType(0), VTK_HEXAHEDRON);
    ASSERT_TRUE(grid->GetCellData()->HasArray("voxelId"));
    ASSERT_TRUE(grid->GetCellData()->HasArray("value"));
    EXPECT_DOUBLE_EQ(grid->GetCellData()->GetArray("value")->GetTuple1(3), 2.5);
}

TEST(Export, VoxelExporterSubsetAndDimensionCheck)
{
    const VoxelMesh mesh = makeBox(3, 1, 1);
    VoxelExporter exporter(mesh, std::vector<VoxelId>{2, 0});
    EXPECT_EQ(exporter.grid()->GetNumberOfCells(), 2);
    EXPECT_EQ(exporter.grid()->GetCellData()->GetArray("voxelId")->GetTuple1(0), 2);
    const VoxelMesh other = makeBox(2, 1, 1);
    EXPECT_THROW(exporter.addField("bad", VoxelField<int>(other)), std::invalid_argument);
    EXPECT_THROW(VoxelExporter(mesh, std::vector<VoxelId>{7}), std::invalid_argument);
}

TEST(Export, QuadMeshWithFields)
{
    TempDir dir;
    QuadMesh quads;
    for (int i = 0; i < 4; ++i)
        quads.addPoint(Eigen::Vector3d(i & 1, i >> 1, 0));
    quads.addCell({0, 1, 3, 2}, 7);
    writeCellMesh(quads, dir.file("q.vtu"), "g", {IntField("vec", {1, 2, 3}, 3)});
    const auto grid = readVtu(dir.file("q.vtu"));
    EXPECT_EQ(grid->GetNumberOfCells(), 1);
    EXPECT_EQ(grid->GetCellType(0), VTK_QUAD);
    EXPECT_EQ(grid->GetCellData()->GetArray("g")->GetTuple1(0), 7);
    EXPECT_EQ(grid->GetCellData()->GetArray("vec")->GetNumberOfComponents(), 3);
    EXPECT_THROW(writeCellMesh(quads, dir.file("bad.vtu"), "g", {IntField("x", {1, 2})}),
                 std::invalid_argument);
}

TEST(Export, PointsAndPolylines)
{
    TempDir dir;
    writePoints({Eigen::Vector3d::Zero(), Eigen::Vector3d::Ones()}, dir.file("p.vtu"),
                {IntField("id", {0, 1})});
    auto grid = readVtu(dir.file("p.vtu"));
    EXPECT_EQ(grid->GetNumberOfCells(), 2);
    EXPECT_EQ(grid->GetCellType(1), VTK_VERTEX);

    writePolylines({{Eigen::Vector3d::Zero(), Eigen::Vector3d::UnitX(), Eigen::Vector3d::Ones()}},
                   dir.file("l.vtu"));
    grid = readVtu(dir.file("l.vtu"));
    EXPECT_EQ(grid->GetNumberOfCells(), 1);
    EXPECT_EQ(grid->GetCellType(0), VTK_POLY_LINE);
    EXPECT_EQ(grid->GetCell(0)->GetNumberOfPoints(), 3);
}

TEST(Export, ExportAllWritesEveryFile)
{
    TempDir dir;
    const VoxelMesh mesh = makeBox(4, 4, 4);
    VoxelMeshCutter cutter(mesh);
    for (const Axis a : {Axis::X, Axis::Y, Axis::Z})
        cutter.cut(mesh.id(1, 1, 1), a);
    cutter.computePrimaryRegions();

    const std::string prefix = dir.file("out");
    const auto files = exportAll(cutter, prefix);
    EXPECT_EQ(files.size(), 8u);
    for (const auto& f : files)
        EXPECT_TRUE(std::filesystem::exists(f)) << f;

    EXPECT_EQ(pvdParts(prefix + "_dual.pvd"), 8);
    EXPECT_EQ(pvdParts(prefix + "_primary.pvd"), 1);
    EXPECT_EQ(pvdParts(prefix + "_primary_skins.pvd"), 1);
    EXPECT_TRUE(std::filesystem::exists(prefix + "_dual/out_dual_7.vtu"));

    // A full box split through its center: every voxel is claimed.
    const auto beforeFlooding = readVtu(prefix + "_before_flooding.vtu");
    EXPECT_EQ(beforeFlooding->GetNumberOfCells(), 64);
    vtkDataArray* claimed = beforeFlooding->GetCellData()->GetArray("primary");
    ASSERT_NE(claimed, nullptr);
    EXPECT_TRUE(beforeFlooding->GetCellData()->HasArray("dual"));
    for (vtkIdType c = 0; c < claimed->GetNumberOfTuples(); ++c)
        EXPECT_EQ(claimed->GetTuple1(c), 0);

    const auto voxels = readVtu(prefix + "_voxels.vtu");
    EXPECT_EQ(voxels->GetNumberOfCells(), 64);
    for (const char* name : {"voxelId", "cell", "cutFaces", "dual", "dualVoxels", "dualNeighbours",
                             "dualParents", "dualChildren", "dualNode", "dualNodeCorner",
                             "dualTarget", "isNode", "primary", "primaryCorner"})
        EXPECT_TRUE(voxels->GetCellData()->HasArray(name)) << name;

    const auto nodes = readVtu(prefix + "_nodes.vtu");
    EXPECT_EQ(nodes->GetNumberOfCells(), 8);
    EXPECT_TRUE(nodes->GetCellData()->HasArray("corner"));

    EXPECT_EQ(readVtu(prefix + "_edges.vtu")->GetNumberOfCells(), 12);
    EXPECT_EQ(readVtu(prefix + "_cuts.vtu")->GetNumberOfCells(), 48);
    const auto skin = readVtu(prefix + "_primary_skins/out_primary_skins_0.vtu");
    EXPECT_EQ(skin->GetNumberOfCells(), 96);
    EXPECT_TRUE(skin->GetCellData()->HasArray("side"));
}

TEST(Export, ExportAllWithoutPrimaryRegions)
{
    TempDir dir;
    const VoxelMesh mesh = makeBox(2, 2, 2);
    VoxelMeshCutter cutter(mesh);
    const auto files = exportAll(cutter, dir.file("out"));
    for (const auto& f : files)
        EXPECT_TRUE(std::filesystem::exists(f)) << f;
    EXPECT_EQ(pvdParts(dir.file("out_primary.pvd")), 0);
    EXPECT_EQ(readVtu(dir.file("out_nodes.vtu"))->GetNumberOfCells(), 1);
}
