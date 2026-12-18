#pragma once

#include "CellMesh.hpp"
#include "VoxelMesh.hpp"
#include "VoxelMeshCutter.hpp"

#include <Eigen/Geometry>
#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <random>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

namespace test
{

using Index3 = VoxelMesh::Index3;

/// An nx * ny * nz grid with every cell filled.
inline VoxelMesh makeBox(int nx, int ny, int nz)
{
    VoxelMesh mesh(nx, ny, nz);
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
                mesh.addVoxel(i, j, k);
    return mesh;
}

/// A fresh directory, removed with its contents on destruction.
class TempDir
{
public:
    TempDir()
    {
        std::random_device rd;
        path_ = std::filesystem::temp_directory_path() /
                ("hexcentric_test_" + std::to_string(rd()) + std::to_string(rd()));
        std::filesystem::create_directories(path_);
    }
    ~TempDir()
    {
        std::error_code ec;
        std::filesystem::remove_all(path_, ec);
    }
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;

    const std::filesystem::path& path() const { return path_; }
    std::string file(const std::string& name) const { return (path_ / name).string(); }

private:
    std::filesystem::path path_;
};

/// Writes a legacy .vtk tetrahedral mesh of an nx * ny * nz block of unit
/// cubes, each split into 6 tetrahedra. Optionally adds boundary triangles,
/// like Gmsh does, which the loader must ignore.
inline void writeTetBlock(const std::string& path, int nx, int ny, int nz,
                          bool withTriangles = false)
{
    auto pid = [&](int x, int y, int z) { return x + (nx + 1) * (y + (ny + 1) * z); };
    const int kuhn[6][4] = {{0, 1, 3, 7}, {0, 1, 5, 7}, {0, 2, 3, 7},
                            {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 4, 6, 7}};
    std::vector<std::vector<int>> cells;
    std::vector<int> types;
    for (int z = 0; z < nz; ++z)
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; ++x)
                for (const auto& t : kuhn)
                {
                    std::vector<int> cell;
                    for (const int c : t)
                        cell.push_back(pid(x + (c & 1), y + ((c >> 1) & 1), z + ((c >> 2) & 1)));
                    cells.push_back(cell);
                    types.push_back(10); // VTK_TETRA
                }
    if (withTriangles)
    {
        cells.push_back({pid(0, 0, 0), pid(1, 0, 0), pid(0, 1, 0)});
        types.push_back(5); // VTK_TRIANGLE
    }

    std::ofstream out(path);
    out << "# vtk DataFile Version 3.0\ntest\nASCII\nDATASET UNSTRUCTURED_GRID\n";
    out << "POINTS " << (nx + 1) * (ny + 1) * (nz + 1) << " double\n";
    for (int z = 0; z <= nz; ++z)
        for (int y = 0; y <= ny; ++y)
            for (int x = 0; x <= nx; ++x)
                out << x << " " << y << " " << z << "\n";
    std::size_t size = 0;
    for (const auto& c : cells)
        size += c.size() + 1;
    out << "CELLS " << cells.size() << " " << size << "\n";
    for (const auto& c : cells)
    {
        out << c.size();
        for (const int p : c)
            out << " " << p;
        out << "\n";
    }
    out << "CELL_TYPES " << types.size() << "\n";
    for (const int t : types)
        out << t << "\n";
}

/// Sum of the area vectors of a quad mesh: zero for a closed surface.
inline Eigen::Vector3d areaSum(const QuadMesh& q)
{
    Eigen::Vector3d s = Eigen::Vector3d::Zero();
    for (const auto& f : q.cells())
        s += 0.5 * (q.point(f[2]) - q.point(f[0])).cross(q.point(f[3]) - q.point(f[1]));
    return s;
}

/// Axis-aligned side a quad faces: 2 * axis + (normal points to +axis).
inline int quadSide(const QuadMesh& s, QuadMesh::CellId q)
{
    return dominantSide(quadNormal(s, q));
}

/// Checks what a VoxelMeshCutter guarantees about its dual regions, whatever
/// cuts were made.
inline ::testing::AssertionResult dualInvariants(VoxelMeshCutter& cutter)
{
    const VoxelMesh& mesh = cutter.mesh();
    const auto duals = cutter.dualRegions();

    // Dual regions partition the voxels, and dualRegionOf agrees.
    std::vector<int> seen(static_cast<std::size_t>(mesh.voxelCount()), 0);
    for (MeshRegion* d : duals)
    {
        if (!d->isLeaf())
            return ::testing::AssertionFailure() << "a dual region has children";
        for (const VoxelId v : d->voxels())
        {
            if (!mesh.isValid(v))
                return ::testing::AssertionFailure() << "invalid voxel " << v;
            ++seen[static_cast<std::size_t>(v)];
            if (&cutter.dualRegionOf(v) != d)
                return ::testing::AssertionFailure() << "dualRegionOf(" << v << ") is wrong";
        }
    }
    for (std::size_t v = 0; v < seen.size(); ++v)
        if (seen[v] != 1)
            return ::testing::AssertionFailure()
                   << "voxel " << v << " is in " << seen[v] << " dual regions";

    // Links: symmetric, and never between different dual regions.
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
        for (int a = 0; a < 3; ++a)
        {
            const VoxelId n = mesh.neighbour(v, static_cast<Axis>(a), +1);
            if (n == EMPTY_VOXEL)
                continue;
            const bool linked = cutter.isLinked(v, static_cast<Axis>(a), +1);
            if (linked != cutter.isLinked(n, static_cast<Axis>(a), -1))
                return ::testing::AssertionFailure() << "asymmetric link at voxel " << v;
            if (linked && &cutter.dualRegionOf(v) != &cutter.dualRegionOf(n))
                return ::testing::AssertionFailure()
                       << "voxels " << v << " and " << n << " are linked across dual regions";
        }

    // Dual adjacency: symmetric, and exactly the regions touching by a face.
    for (MeshRegion* d : duals)
    {
        std::set<MeshRegion*> touching;
        for (const VoxelId v : d->voxels())
            mesh.forEachNeighbour(v, [&](VoxelId n) {
                MeshRegion* other = &cutter.dualRegionOf(n);
                if (other != d)
                    touching.insert(other);
            });
        const auto& neighbours = cutter.dualNeighbours(*d);
        if (std::set<MeshRegion*>(neighbours.begin(), neighbours.end()) != touching)
            return ::testing::AssertionFailure() << "dual adjacency does not match the faces";
        for (MeshRegion* n : neighbours)
            if (!cutter.dualNeighbours(*n).count(d))
                return ::testing::AssertionFailure() << "asymmetric dual adjacency";
    }

    // One cut quad per cut link.
    std::size_t cutLinks = 0;
    for (VoxelId v = 0; v < mesh.voxelCount(); ++v)
        for (int a = 0; a < 3; ++a)
            if (mesh.neighbour(v, static_cast<Axis>(a), +1) != EMPTY_VOXEL &&
                !cutter.isLinked(v, static_cast<Axis>(a), +1))
                ++cutLinks;
    if (cutLinks != cutter.cuts().cellCount())
        return ::testing::AssertionFailure() << cutLinks << " cut links but "
                                             << cutter.cuts().cellCount() << " cut quads";

    return ::testing::AssertionSuccess();
}

/// Checks what computePrimaryRegions() guarantees after it succeeded.
inline ::testing::AssertionResult primaryInvariants(const VoxelMeshCutter& cutter)
{
    const VoxelMesh& mesh = cutter.mesh();
    const auto& primaries = cutter.primaryRegions();
    const auto field = cutter.primaryRegionField();

    // Primary regions are disjoint and agree with the field.
    std::vector<int> owner(static_cast<std::size_t>(mesh.voxelCount()), -1);
    for (std::size_t p = 0; p < primaries.size(); ++p)
        for (const VoxelId v : primaries[p].region->voxels())
        {
            if (owner[static_cast<std::size_t>(v)] != -1)
                return ::testing::AssertionFailure() << "voxel " << v << " in two primaries";
            owner[static_cast<std::size_t>(v)] = static_cast<int>(p);
            if (field(mesh.position(v)) != static_cast<int>(p))
                return ::testing::AssertionFailure() << "primaryRegionField disagrees at " << v;
        }

    auto touches = [&](const Index3& node, int p) {
        for (int c = 0; c < 8; ++c)
        {
            const Index3 cell = node - Index3(c & 1, (c >> 1) & 1, (c >> 2) & 1);
            if (mesh.contains(cell) && mesh.id(cell) != EMPTY_VOXEL &&
                owner[static_cast<std::size_t>(mesh.id(cell))] == p)
                return true;
        }
        return false;
    };

    for (std::size_t p = 0; p < primaries.size(); ++p)
    {
        const auto& primary = primaries[p];
        // 8 distinct dual regions, each node inside the primary region.
        std::set<const MeshRegion*> distinct(primary.duals.begin(), primary.duals.end());
        if (distinct.size() != 8)
            return ::testing::AssertionFailure() << "primary " << p << " has repeated duals";
        for (const MeshRegion* d : primary.duals)
            if (!touches(cutter.node(*d), static_cast<int>(p)))
                return ::testing::AssertionFailure() << "a node is outside primary " << p;

        // Edges join the right duals, along the right axis.
        for (int k = 0; k < 12; ++k)
        {
            const auto& e = cutter.primaryEdges()[static_cast<std::size_t>(primary.edges[static_cast<std::size_t>(k)])];
            const int c0 = VoxelMeshCutter::boxEdgeCorner(k);
            const int c1 = c0 | (1 << VoxelMeshCutter::boxEdgeAxis(k));
            if (e.duals[0] != primary.duals[static_cast<std::size_t>(c0)] ||
                e.duals[1] != primary.duals[static_cast<std::size_t>(c1)] ||
                static_cast<int>(e.axis) != VoxelMeshCutter::boxEdgeAxis(k))
                return ::testing::AssertionFailure() << "edge " << k << " of primary " << p
                                                     << " does not match its corners";
        }

        // One side per skin quad, and all 6 sides used.
        const auto& skin = primary.region->boundaries();
        if (primary.skinFaces.size() != skin.cellCount())
            return ::testing::AssertionFailure() << "skinFaces size mismatch in primary " << p;
        std::set<int> sides(primary.skinFaces.begin(), primary.skinFaces.end());
        if (!primary.region->empty() && sides.size() != 6)
            return ::testing::AssertionFailure()
                   << "primary " << p << " skin uses " << sides.size() << " sides";
    }

    // Nodes stay on the open surface, except those of inner dual regions (a
    // parent and a child on every axis); edge paths too, except between 4
    // primary regions.
    auto isInner = [&](const MeshRegion& dual) {
        const auto info = cutter.dualInfo(dual);
        for (int a = 0; a < 3; ++a)
            if (info.parents[a].empty() || info.children[a].empty())
                return false;
        return true;
    };
    auto cornerOnOpenSurface = [&](const Index3& corner) {
        int around = 0;
        mesh.forEachVoxelAroundCorner(corner, [&](VoxelId, int) { ++around; });
        return around < 8;
    };
    auto gridEdgeOnOpenSurface = [&](const Index3& a, const Index3& b) {
        int axis = 0;
        while (a[axis] == b[axis])
            ++axis;
        for (const Index3& cell : VoxelMesh::cellsAroundEdge(a.min(b), axisFromIndex(axis)))
            if (mesh.voxelAt(cell) == EMPTY_VOXEL)
                return true;
        return false;
    };
    for (const auto& p : primaries)
        for (const MeshRegion* d : p.duals)
            if (!isInner(*d) && !cornerOnOpenSurface(cutter.node(*d)))
                return ::testing::AssertionFailure() << "a node of a non-inner dual region is not on the open surface";
    for (const auto& e : cutter.primaryEdges())
    {
        if (e.primaries.size() == 4)
            continue;
        for (std::size_t i = 0; i + 1 < e.path.size(); ++i)
            if (!gridEdgeOnOpenSurface(mesh.cornerFromIndex(e.path[i]), mesh.cornerFromIndex(e.path[i + 1])))
                return ::testing::AssertionFailure() << "an edge path of fewer than 4 primary regions leaves the open surface";
    }

    // Edge paths: from node to node, one grid step at a time.
    for (const auto& e : cutter.primaryEdges())
    {
        if (e.path.size() < 2)
            return ::testing::AssertionFailure() << "edge path too short";
        if (e.path.front() != mesh.cornerIndex(cutter.node(*e.duals[0])) ||
            e.path.back() != mesh.cornerIndex(cutter.node(*e.duals[1])))
            return ::testing::AssertionFailure() << "edge path does not join its nodes";
        for (std::size_t i = 0; i + 1 < e.path.size(); ++i)
        {
            const Index3 a = mesh.cornerFromIndex(e.path[i]);
            const Index3 b = mesh.cornerFromIndex(e.path[i + 1]);
            if ((a - b).abs().sum() != 1)
                return ::testing::AssertionFailure() << "edge path is not a grid path";
        }
    }
    return ::testing::AssertionSuccess();
}

} // namespace test
