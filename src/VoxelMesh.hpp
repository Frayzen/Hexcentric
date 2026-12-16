#pragma once

#include "MeshTraits.hpp"

#include <Eigen/Core>
#include <unsupported/Eigen/CXX11/Tensor>

#include <array>
#include <cassert>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>

/// Identifier of a voxel in a VoxelMesh.
using VoxelId = std::int32_t;

/// Id stored in grid cells that hold no voxel.
inline constexpr VoxelId EMPTY_VOXEL = -1;

/// A grid axis.
enum class Axis : int
{
    X = 0,
    Y = 1,
    Z = 2,
};

/// A set of axes, combinable with |, e.g. AxisMask::X | AxisMask::Z.
enum class AxisMask : std::uint8_t
{
    None = 0,
    X = 1 << 0,
    Y = 1 << 1,
    Z = 1 << 2,
    XY = X | Y,
    XZ = X | Z,
    YZ = Y | Z,
    All = X | Y | Z,
};

constexpr AxisMask operator|(AxisMask a, AxisMask b)
{
    return static_cast<AxisMask>(static_cast<std::uint8_t>(a) | static_cast<std::uint8_t>(b));
}
constexpr AxisMask operator&(AxisMask a, AxisMask b)
{
    return static_cast<AxisMask>(static_cast<std::uint8_t>(a) & static_cast<std::uint8_t>(b));
}
constexpr AxisMask toMask(Axis a)
{
    return static_cast<AxisMask>(1 << static_cast<int>(a));
}
constexpr bool hasAxis(AxisMask mask, Axis a)
{
    return (mask & toMask(a)) != AxisMask::None;
}

/// Which cells count as neighbours of a cell.
enum class Connectivity : int
{
    Face = 1,   //  6 neighbours: offset along one axis
    Edge = 2,   // 18 neighbours: offset along up to two axes
    Vertex = 3, // 26 neighbours: offset along up to three axes
};

/// A regular 3D grid of cells, each either empty or holding one voxel.
///
/// The mesh stores no per-voxel data, only topology: every non-empty cell holds
/// a unique VoxelId. Ids are dense, in [0, voxelCount()), so per-voxel data can
/// live in plain arrays indexed by id.
///
///   cell -> id : id(i, j, k)     (EMPTY_VOXEL if the cell is empty)
///   id -> cell : position(id)
///
/// Cells are indexed (i, j, k) along (x, y, z). Storage is column-major, so
/// i varies fastest — the same layout as vtkImageData, which lets the buffer
/// be handed to VTK without reordering.
///
/// The grid is placed in world space by an origin (the min corner of cell
/// (0, 0, 0)) and a per-axis voxel size.
class VoxelMesh
{
public:
    using Storage = Eigen::Tensor<VoxelId, 3, Eigen::ColMajor>;
    using Index = Eigen::Index;
    using Index3 = Eigen::Array<Index, 3, 1>;
    using Vec3 = Eigen::Vector3d;

    VoxelMesh() = default;

    /// An nx * ny * nz grid with every cell empty.
    VoxelMesh(Index nx, Index ny, Index nz,
              const Vec3& voxelSize = Vec3::Ones(),
              const Vec3& origin = Vec3::Zero())
        : voxelSize_(voxelSize), origin_(origin)
    {
        assert((voxelSize.array() > 0.0).all());
        resize(nx, ny, nz);
    }

    // --- Grid dimensions ----------------------------------------------------

    Index nx() const { return ids_.dimension(0); }
    Index ny() const { return ids_.dimension(1); }
    Index nz() const { return ids_.dimension(2); }
    Index3 dims() const { return {nx(), ny(), nz()}; }
    /// Number of cells in the grid, empty or not.
    Index size() const { return ids_.size(); }

    /// Reallocates the grid. All voxels are removed.
    void resize(Index nx, Index ny, Index nz)
    {
        assert(nx >= 0 && ny >= 0 && nz >= 0);
        ids_.resize(nx, ny, nz);
        clear();
    }

    bool contains(Index i, Index j, Index k) const
    {
        return i >= 0 && j >= 0 && k >= 0 && i < nx() && j < ny() && k < nz();
    }
    bool contains(const Index3& ijk) const { return contains(ijk[0], ijk[1], ijk[2]); }

    // --- Voxels -------------------------------------------------------------

    /// Number of non-empty cells. Valid ids are [0, voxelCount()).
    Index voxelCount() const { return static_cast<Index>(positions_.size()); }
    bool isValid(VoxelId id) const { return id >= 0 && id < voxelCount(); }

    /// Id of the voxel in cell (i, j, k), or EMPTY_VOXEL.
    VoxelId id(Index i, Index j, Index k) const
    {
        assert(contains(i, j, k));
        return ids_(i, j, k);
    }
    VoxelId id(const Index3& ijk) const { return id(ijk[0], ijk[1], ijk[2]); }

    bool isEmpty(Index i, Index j, Index k) const { return id(i, j, k) == EMPTY_VOXEL; }
    bool isEmpty(const Index3& ijk) const { return id(ijk) == EMPTY_VOXEL; }

    /// Cell holding voxel `id`.
    const Index3& position(VoxelId id) const
    {
        assert(isValid(id));
        return positions_[static_cast<std::size_t>(id)];
    }

    /// Places a voxel in cell ijk and returns its id. If the cell already holds
    /// one, its id is returned unchanged.
    VoxelId addVoxel(const Index3& ijk)
    {
        VoxelId& cell = cellRef(ijk);
        if (cell == EMPTY_VOXEL)
        {
            cell = static_cast<VoxelId>(positions_.size());
            positions_.push_back(ijk);
        }
        return cell;
    }
    VoxelId addVoxel(Index i, Index j, Index k) { return addVoxel(Index3(i, j, k)); }

    /// Empties cell ijk. To keep ids dense, the voxel with the last id takes
    /// the removed id: any per-voxel data indexed by id must be moved the same
    /// way (data[removed] = data[last]; pop last). Returns the removed id, or
    /// EMPTY_VOXEL if the cell was already empty.
    VoxelId removeVoxel(const Index3& ijk)
    {
        VoxelId& cell = cellRef(ijk);
        const VoxelId removed = cell;
        if (removed == EMPTY_VOXEL)
            return EMPTY_VOXEL;

        const VoxelId last = static_cast<VoxelId>(positions_.size() - 1);
        if (removed != last)
        {
            const Index3 moved = positions_.back();
            positions_[static_cast<std::size_t>(removed)] = moved;
            cellRef(moved) = removed;
        }
        positions_.pop_back();
        cell = EMPTY_VOXEL;
        return removed;
    }
    VoxelId removeVoxel(Index i, Index j, Index k) { return removeVoxel(Index3(i, j, k)); }

    /// Empties every cell.
    void clear()
    {
        ids_.setConstant(EMPTY_VOXEL);
        positions_.clear();
    }

    /// Cell -> id tensor, for Eigen tensor expressions. Read-only: use
    /// addVoxel / removeVoxel to edit, so ids stay consistent.
    const Storage& tensor() const { return ids_; }

    /// Raw contiguous id buffer (x fastest), e.g. for VTK interop.
    const VoxelId* data() const { return ids_.data(); }

    // --- Traversal ----------------------------------------------------------
    //
    // Neighbours are the voxels in nearby cells: empty cells and cells outside
    // the grid are skipped. A neighbour is described by its id and its offset
    // from the visited cell (each component in {-1, 0, 1}).
    //
    // Offsets are filtered by:
    //   - connectivity: how many axes the offset may move along (Face = 1...);
    //   - an axis mask: the offset may only move along axes in the mask.
    // E.g. (Face, XY) gives the 4 in-plane face neighbours; (Edge, XY) the 8
    // neighbours in the XY plane.
    //
    // Callbacks and predicates take either (VoxelId) or
    // (VoxelId, const Index3& offset).

    /// Calls f on every neighbour voxel of cell ijk. The cell itself may be
    /// empty, e.g. to look around a cell before filling it.
    template <typename F>
    void forEachNeighbour(const Index3& ijk, F&& f,
                          Connectivity connectivity = Connectivity::Face,
                          AxisMask mask = AxisMask::All) const
    {
        const int maxMoved = static_cast<int>(connectivity);
        for (Index dk = -1; dk <= 1; ++dk)
            for (Index dj = -1; dj <= 1; ++dj)
                for (Index di = -1; di <= 1; ++di)
                {
                    const Index3 offset(di, dj, dk);
                    const int moved = static_cast<int>((offset != 0).count());
                    if (moved == 0 || moved > maxMoved || !offsetInMask(offset, mask))
                        continue;

                    const Index3 n = ijk + offset;
                    if (!contains(n))
                        continue;
                    const VoxelId nid = ids_(n[0], n[1], n[2]);
                    if (nid != EMPTY_VOXEL)
                        invokeVisitor(f, nid, offset);
                }
    }

    /// Calls f on every neighbour voxel of voxel `id`.
    template <typename F>
    void forEachNeighbour(VoxelId id, F&& f,
                          Connectivity connectivity = Connectivity::Face,
                          AxisMask mask = AxisMask::All) const
    {
        forEachNeighbour(position(id), std::forward<F>(f), connectivity, mask);
    }

    /// Voxel in the cell at `offset` from voxel `id`, or EMPTY_VOXEL if that
    /// cell is empty or outside the grid.
    VoxelId neighbour(VoxelId id, const Index3& offset) const
    {
        const Index3 n = position(id) + offset;
        return contains(n) ? ids_(n[0], n[1], n[2]) : EMPTY_VOXEL;
    }

    /// Voxel one step along `axis` from voxel `id`, in direction `dir`
    /// (+1 or -1), or EMPTY_VOXEL.
    VoxelId neighbour(VoxelId id, Axis axis, int dir) const
    {
        assert(dir == 1 || dir == -1);
        Index3 offset = Index3::Zero();
        offset[static_cast<int>(axis)] = dir;
        return neighbour(id, offset);
    }

    /// All neighbour voxels of voxel `id`.
    std::vector<VoxelId> neighbours(VoxelId id,
                                    Connectivity connectivity = Connectivity::Face) const
    {
        return neighbours(id, AxisMask::All, connectivity);
    }

    /// Neighbour voxels of voxel `id` along `axis` (at most 2: -1 and +1).
    std::vector<VoxelId> neighbours(VoxelId id, Axis axis) const
    {
        return neighbours(id, toMask(axis), Connectivity::Face);
    }

    /// Neighbour voxels of voxel `id` moving only along the axes in `mask`.
    std::vector<VoxelId> neighbours(VoxelId id, AxisMask mask,
                                    Connectivity connectivity = Connectivity::Face) const
    {
        std::vector<VoxelId> result;
        forEachNeighbour(id, [&](VoxelId n) { result.push_back(n); }, connectivity, mask);
        return result;
    }

    /// Neighbour voxels of voxel `id` for which `pred` returns true.
    template <typename Pred>
    std::vector<VoxelId> neighboursIf(VoxelId id, Pred&& pred,
                                      Connectivity connectivity = Connectivity::Face,
                                      AxisMask mask = AxisMask::All) const
    {
        std::vector<VoxelId> result;
        forEachNeighbour(
            id,
            [&](VoxelId n, const Index3& offset) {
                if (invokeVisitor(pred, n, offset))
                    result.push_back(n);
            },
            connectivity, mask);
        return result;
    }

    // --- World-space mapping ------------------------------------------------

    const Vec3& origin() const { return origin_; }
    const Vec3& voxelSize() const { return voxelSize_; }
    void setOrigin(const Vec3& origin) { origin_ = origin; }
    void setVoxelSize(const Vec3& size)
    {
        assert((size.array() > 0.0).all());
        voxelSize_ = size;
    }

    /// World-space center of cell (i, j, k).
    Vec3 cellCenter(const Index3& ijk) const
    {
        return origin_ + ((ijk.cast<double>() + 0.5) * voxelSize_.array()).matrix();
    }
    Vec3 cellCenter(Index i, Index j, Index k) const { return cellCenter(Index3(i, j, k)); }

    /// World-space center of voxel `id`.
    Vec3 voxelCenter(VoxelId id) const { return cellCenter(position(id)); }

    /// Index of the cell containing world point p. May lie outside the grid;
    /// check with contains().
    Index3 worldToCell(const Vec3& p) const
    {
        const Eigen::Array3d rel = (p - origin_).array() / voxelSize_.array();
        return rel.floor().cast<Index>();
    }

    // --- Grid corners and faces ---------------------------------------------
    //
    // Corners are the (nx + 1) * (ny + 1) * (nz + 1) points of the grid; cell
    // (i, j, k) spans corners (i, j, k) to (i + 1, j + 1, k + 1).

    /// Unique linear index of grid corner c, x fastest.
    Index cornerIndex(const Index3& c) const
    {
        return c[0] + (nx() + 1) * (c[1] + (ny() + 1) * c[2]);
    }

    /// Number of grid corners: (nx + 1) * (ny + 1) * (nz + 1).
    Index cornerCount() const { return (nx() + 1) * (ny() + 1) * (nz() + 1); }

    /// Grid corner with linear index `index` (inverse of cornerIndex).
    Index3 cornerFromIndex(Index index) const
    {
        const Index sx = nx() + 1, sy = ny() + 1;
        return {index % sx, (index / sx) % sy, index / (sx * sy)};
    }

    bool containsCorner(const Index3& c) const
    {
        return (c >= 0).all() && c[0] <= nx() && c[1] <= ny() && c[2] <= nz();
    }

    /// World-space position of grid corner c.
    Vec3 cornerPosition(const Index3& c) const
    {
        return origin_ + (c.cast<double>() * voxelSize_.array()).matrix();
    }

    /// Corners of the face of cell ijk on the `dir` side (+1 or -1) of `axis`,
    /// counter-clockwise seen from outside the cell, so the face normal points
    /// out of the cell.
    static std::array<Index3, 4> faceCorners(const Index3& ijk, Axis axis, int dir)
    {
        assert(dir == 1 || dir == -1);
        const int a = static_cast<int>(axis);
        Index3 eb = Index3::Zero(), ec = Index3::Zero(), base = ijk;
        eb[(a + 1) % 3] = 1;
        ec[(a + 2) % 3] = 1;
        // Walking b then c (cyclic after a) turns around +axis.
        if (dir > 0)
        {
            base[a] += 1;
            return {base, base + eb, base + eb + ec, base + ec};
        }
        return {base, base + ec, base + eb + ec, base + eb};
    }

    /// Whether the grid edge from corner c to c + 1 along `axis` is a sharp
    /// edge of the mesh's surface: the two surface quads meeting there have
    /// different normals. Of the 4 cells around the edge, that is when 1 is
    /// filled (a ridge) or 3 are (a valley); 2 side by side make a flat
    /// surface, 2 diagonal a non-manifold edge. Cells outside the grid count
    /// as empty.
    bool isSharpEdge(const Index3& c, Axis axis) const
    {
        const int a = static_cast<int>(axis);
        int filled = 0;
        for (int u = 0; u < 2; ++u)
            for (int w = 0; w < 2; ++w)
            {
                Index3 cell = c;
                cell[(a + 1) % 3] -= u;
                cell[(a + 2) % 3] -= w;
                filled += contains(cell) && ids_(cell[0], cell[1], cell[2]) != EMPTY_VOXEL;
            }
        return filled == 1 || filled == 3;
    }

    /// World-space axis-aligned bounds of the whole grid.
    Vec3 boundsMin() const { return origin_; }
    Vec3 boundsMax() const
    {
        return origin_ + (dims().cast<double>() * voxelSize_.array()).matrix();
    }

private:
    static bool offsetInMask(const Index3& offset, AxisMask mask)
    {
        for (int a = 0; a < 3; ++a)
            if (offset[a] != 0 && !hasAxis(mask, static_cast<Axis>(a)))
                return false;
        return true;
    }

    /// Calls f(id, offset) or f(id), whichever f accepts.
    template <typename F>
    static decltype(auto) invokeVisitor(F& f, VoxelId id, const Index3& offset)
    {
        if constexpr (std::is_invocable_v<F&, VoxelId, const Index3&>)
            return f(id, offset);
        else
        {
            static_assert(std::is_invocable_v<F&, VoxelId>,
                          "Neighbour callback must take (VoxelId) or (VoxelId, const Index3&)");
            return f(id);
        }
    }

    VoxelId& cellRef(const Index3& ijk)
    {
        assert(contains(ijk));
        return ids_(ijk[0], ijk[1], ijk[2]);
    }

    Storage ids_;                     // cell -> id (EMPTY_VOXEL if empty)
    std::vector<Index3> positions_;   // id -> cell
    Vec3 voxelSize_ = Vec3::Ones();
    Vec3 origin_ = Vec3::Zero();
};

/// Lets generic mesh algorithms (Flooder...) work on a VoxelMesh. Elements are
/// voxels; the default neighbourhood is face connectivity.
template <>
struct MeshTraits<VoxelMesh>
{
    using Id = VoxelId;
    static constexpr Id invalid = EMPTY_VOXEL;

    static std::size_t elementCount(const VoxelMesh& mesh)
    {
        return static_cast<std::size_t>(mesh.voxelCount());
    }
    static std::size_t index(Id id) { return static_cast<std::size_t>(id); }

    template <typename F>
    static void forEachNeighbour(const VoxelMesh& mesh, Id id, F&& f)
    {
        mesh.forEachNeighbour(id, [&](VoxelId n) { f(n); });
    }
};

/// A neighbourhood for generic algorithms (e.g. Flooder::setNeighbourhood)
/// using the given connectivity and axes.
inline auto voxelNeighbourhood(Connectivity connectivity, AxisMask mask = AxisMask::All)
{
    return [connectivity, mask](const VoxelMesh& mesh, VoxelId id, const auto& visit) {
        mesh.forEachNeighbour(id, [&](VoxelId n) { visit(n); }, connectivity, mask);
    };
}

/// The grid corners of a VoxelMesh as a graph: each corner is linked to its 6
/// axis neighbours (the grid edges). Ids are VoxelMesh::cornerIndex values.
/// Lets generic algorithms (Flooder...) walk along grid edges.
struct VoxelCornerGraph
{
    const VoxelMesh& mesh;
};

template <>
struct MeshTraits<VoxelCornerGraph>
{
    using Id = VoxelMesh::Index;
    static constexpr Id invalid = -1;

    static std::size_t elementCount(const VoxelCornerGraph& g)
    {
        return static_cast<std::size_t>(g.mesh.cornerCount());
    }
    static std::size_t index(Id id) { return static_cast<std::size_t>(id); }

    template <typename F>
    static void forEachNeighbour(const VoxelCornerGraph& g, Id id, F&& f)
    {
        const VoxelMesh::Index3 c = g.mesh.cornerFromIndex(id);
        for (int a = 0; a < 3; ++a)
            for (const int dir : {-1, 1})
            {
                VoxelMesh::Index3 n = c;
                n[a] += dir;
                if (g.mesh.containsCorner(n))
                    f(g.mesh.cornerIndex(n));
            }
    }
};
