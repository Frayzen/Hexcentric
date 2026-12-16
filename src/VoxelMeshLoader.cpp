#include "VoxelMeshLoader.hpp"

#include <Eigen/Dense>

#include <vtkCellType.h>
#include <vtkCellTypeUtilities.h>
#include <vtkIdList.h>
#include <vtkNew.h>
#include <vtkSmartPointer.h>
#include <vtkUnstructuredGrid.h>
#include <vtkUnstructuredGridReader.h>
#include <vtkXMLUnstructuredGridReader.h>

#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace
{

using Index = VoxelMesh::Index;
using Index3 = VoxelMesh::Index3;
using Vec3 = VoxelMesh::Vec3;

bool endsWith(const std::string& s, const std::string& suffix)
{
    return s.size() >= suffix.size() &&
           s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

vtkSmartPointer<vtkUnstructuredGrid> readGrid(const std::string& path)
{
    if (!std::ifstream(path))
        throw std::runtime_error("cannot open '" + path + "'");

    vtkSmartPointer<vtkUnstructuredGrid> grid;
    if (endsWith(path, ".vtu"))
    {
        vtkNew<vtkXMLUnstructuredGridReader> reader;
        if (!reader->CanReadFile(path.c_str()))
            throw std::runtime_error("cannot read '" + path + "' as a .vtu file");
        reader->SetFileName(path.c_str());
        reader->Update();
        grid = reader->GetOutput();
    }
    else
    {
        vtkNew<vtkUnstructuredGridReader> reader;
        reader->SetFileName(path.c_str());
        if (!reader->IsFileUnstructuredGrid())
            throw std::runtime_error("'" + path + "' is not a legacy VTK unstructured grid");
        reader->Update();
        grid = reader->GetOutput();
    }

    if (!grid || grid->GetNumberOfCells() == 0)
        throw std::runtime_error("'" + path + "' contains no cells");
    return grid;
}

/// Cubic voxels, sized so the shortest axis of `grid`'s bounds spans
/// `minVoxelsPerAxis` of them; every cell empty.
VoxelMesh emptyGridCovering(vtkUnstructuredGrid& grid, int minVoxelsPerAxis, const std::string& path)
{
    double b[6];
    grid.GetBounds(b);
    const Vec3 lo(b[0], b[2], b[4]);
    const Vec3 extent = Vec3(b[1], b[3], b[5]) - lo;
    if (!(extent.minCoeff() > 0.0))
        throw std::runtime_error("'" + path + "' is flat along at least one axis");

    const double voxelSize = extent.minCoeff() / minVoxelsPerAxis;
    // The tolerance stops rounding error from adding a spurious extra layer.
    const Index3 dims = ((extent.array() / voxelSize) - 1e-9).ceil().cast<Index>().max(Index(1));
    return VoxelMesh(dims[0], dims[1], dims[2], Vec3::Constant(voxelSize), lo);
}

/// Adds a voxel for every empty cell whose center lies in the tetrahedron.
void fillTetrahedron(const std::array<Vec3, 4>& p, VoxelMesh& mesh)
{
    // Barycentric coordinates of x: T^-1 (x - p0), with T = [p1-p0 p2-p0 p3-p0].
    Eigen::Matrix3d T;
    for (int v = 0; v < 3; ++v)
        T.col(v) = p[v + 1] - p[0];
    if (std::abs(T.determinant()) < 1e-300)
        return;
    const Eigen::Matrix3d toBarycentric = T.inverse();
    constexpr double tolerance = 1e-9; // so that shared faces leave no gaps

    Vec3 pmin = p[0], pmax = p[0];
    for (int v = 1; v < 4; ++v)
    {
        pmin = pmin.cwiseMin(p[v]);
        pmax = pmax.cwiseMax(p[v]);
    }
    const Vec3 lo = mesh.origin();
    const double h = mesh.voxelSize()[0];
    const Index3 firstCell = (((pmin - lo).array() / h) - 0.5).ceil().cast<Index>().max(Index(0));
    const Index3 lastCell = (((pmax - lo).array() / h) - 0.5).floor().cast<Index>().min(mesh.dims() - 1);

    for (Index k = firstCell[2]; k <= lastCell[2]; ++k)
        for (Index j = firstCell[1]; j <= lastCell[1]; ++j)
            for (Index i = firstCell[0]; i <= lastCell[0]; ++i)
            {
                if (!mesh.isEmpty(i, j, k))
                    continue;
                const Vec3 l = toBarycentric * (mesh.cellCenter(i, j, k) - p[0]);
                if ((l.array() >= -tolerance).all() && l.sum() <= 1.0 + tolerance)
                    mesh.addVoxel(i, j, k);
            }
}

std::array<Vec3, 4> tetrahedronPoints(vtkUnstructuredGrid& grid, vtkIdType cell)
{
    vtkNew<vtkIdList> pointIds;
    grid.GetCellPoints(cell, pointIds);
    std::array<Vec3, 4> points;
    for (int v = 0; v < 4; ++v)
        grid.GetPoint(pointIds->GetId(v), points[v].data());
    return points;
}

bool isVolumeCell(int type)
{
    return vtkCellTypeUtilities::GetDimension(static_cast<unsigned char>(type)) == 3;
}

} // namespace

VoxelMesh loadTetMesh(const std::string& path, int minVoxelsPerAxis)
{
    if (minVoxelsPerAxis < 1)
        throw std::invalid_argument("minVoxelsPerAxis must be at least 1");

    const vtkSmartPointer<vtkUnstructuredGrid> grid = readGrid(path);
    VoxelMesh mesh = emptyGridCovering(*grid, minVoxelsPerAxis, path);

    // Points, lines and triangles (e.g. Gmsh boundary elements) are skipped
    // silently; other volume cells are worth a warning.
    vtkIdType skippedVolumeCells = 0;
    for (vtkIdType cell = 0; cell < grid->GetNumberOfCells(); ++cell)
    {
        const int type = grid->GetCellType(cell);
        if (type == VTK_TETRA)
            fillTetrahedron(tetrahedronPoints(*grid, cell), mesh);
        else if (isVolumeCell(type))
            ++skippedVolumeCells;
    }
    if (skippedVolumeCells > 0)
        std::cerr << "loadTetMesh: ignored " << skippedVolumeCells << " non-tetrahedral volume cell(s)\n";
    return mesh;
}
