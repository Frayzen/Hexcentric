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

} // namespace

VoxelMesh loadTetMesh(const std::string& path, int minVoxelsPerAxis)
{
    if (minVoxelsPerAxis < 1)
        throw std::invalid_argument("minVoxelsPerAxis must be at least 1");

    const vtkSmartPointer<vtkUnstructuredGrid> grid = readGrid(path);

    // --- Grid geometry: cubic voxels sized on the shortest axis -------------
    double b[6];
    grid->GetBounds(b);
    const Vec3 lo(b[0], b[2], b[4]);
    const Vec3 extent = Vec3(b[1], b[3], b[5]) - lo;

    const double minExtent = extent.minCoeff();
    if (!(minExtent > 0.0))
        throw std::runtime_error("'" + path + "' is flat along at least one axis");

    const double h = minExtent / minVoxelsPerAxis;
    // The small tolerance stops rounding error from adding a spurious extra
    // layer (e.g. on the shortest axis, extent / h should be exactly an integer).
    const Index3 dims =
        ((extent.array() / h) - 1e-9).ceil().cast<Index>().max(Index(1));

    VoxelMesh mesh(dims[0], dims[1], dims[2], Vec3::Constant(h), lo);

    // --- Fill: a voxel per cell whose center is inside a tetrahedron --------
    constexpr double eps = 1e-9; // barycentric tolerance, so shared faces leave no gaps
    vtkNew<vtkIdList> pointIds;
    vtkIdType skipped = 0;

    for (vtkIdType c = 0; c < grid->GetNumberOfCells(); ++c)
    {
        const int type = grid->GetCellType(c);
        if (type != VTK_TETRA)
        {
            // Points, lines and triangles (e.g. Gmsh boundary elements) are
            // expected; other volume cells are worth a warning.
            if (vtkCellTypeUtilities::GetDimension(static_cast<unsigned char>(type)) == 3)
                ++skipped;
            continue;
        }

        grid->GetCellPoints(c, pointIds);
        std::array<Vec3, 4> p;
        for (int v = 0; v < 4; ++v)
            grid->GetPoint(pointIds->GetId(v), p[v].data());

        // Barycentric coordinates of x: T^-1 (x - p0), with T = [p1-p0 p2-p0 p3-p0].
        Eigen::Matrix3d T;
        for (int v = 0; v < 3; ++v)
            T.col(v) = p[v + 1] - p[0];
        if (std::abs(T.determinant()) < 1e-300)
            continue; // degenerate tetrahedron
        const Eigen::Matrix3d Tinv = T.inverse();

        // Cells whose center lies in the tetrahedron's bounding box.
        Vec3 pmin = p[0], pmax = p[0];
        for (int v = 1; v < 4; ++v)
        {
            pmin = pmin.cwiseMin(p[v]);
            pmax = pmax.cwiseMax(p[v]);
        }
        const Index3 cmin = (((pmin - lo).array() / h) - 0.5).ceil().cast<Index>().max(Index(0));
        const Index3 cmax =
            (((pmax - lo).array() / h) - 0.5).floor().cast<Index>().min(dims - 1);

        for (Index k = cmin[2]; k <= cmax[2]; ++k)
            for (Index j = cmin[1]; j <= cmax[1]; ++j)
                for (Index i = cmin[0]; i <= cmax[0]; ++i)
                {
                    if (!mesh.isEmpty(i, j, k))
                        continue;
                    const Vec3 l = Tinv * (mesh.cellCenter(i, j, k) - p[0]);
                    if ((l.array() >= -eps).all() && l.sum() <= 1.0 + eps)
                        mesh.addVoxel(i, j, k);
                }
    }

    if (skipped > 0)
        std::cerr << "loadTetMesh: ignored " << skipped << " non-tetrahedral volume cell(s)\n";

    return mesh;
}
