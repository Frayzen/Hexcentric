#include "VoxelMeshCutter.hpp"

#include "Flooder.hpp"
#include "QuadMeshAdjacency.hpp"
#include "ShortestPath.hpp"

#include <Eigen/Geometry>

#include <algorithm>
#include <cassert>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <queue>
#include <numeric>
#include <utility>

namespace
{

using Index3 = VoxelMesh::Index3;

std::vector<VoxelId> allVoxels(const VoxelMesh& mesh)
{
    std::vector<VoxelId> ids(static_cast<std::size_t>(mesh.voxelCount()));
    std::iota(ids.begin(), ids.end(), VoxelId{0});
    return ids;
}

const char* axisName(Axis axis)
{
    switch (axis)
    {
    case Axis::X: return "X";
    case Axis::Y: return "Y";
    case Axis::Z: return "Z";
    }
    return "?";
}

/// The axis and direction of a face-neighbour offset.
std::pair<Axis, int> faceOf(const Index3& offset)
{
    for (int a = 0; a < 3; ++a)
        if (offset[a] != 0)
            return {static_cast<Axis>(a), static_cast<int>(offset[a])};
    assert(false && "offset is not a face offset");
    return {Axis::X, 0};
}

/// A leaf region the cut goes through, and how it would be split.
struct Split
{
    MeshRegion* region = nullptr;
    std::vector<VoxelId> lowSeeds;  // surface voxels whose +axis link is cut
    std::vector<VoxelId> highSeeds; // their +axis neighbours
    std::vector<VoxelId> low;       // side of the surface
    std::vector<VoxelId> high;      // side beyond it
};

} // namespace

VoxelMeshCutter::VoxelMeshCutter(const VoxelMesh& mesh)
    : mesh_(mesh),
      dualRoot_(mesh, allVoxels(mesh)),
      dualRegionOf_(static_cast<std::size_t>(mesh.voxelCount()), &dualRoot_),
      cutFaces_(static_cast<std::size_t>(mesh.voxelCount()), 0),
      visibility_(static_cast<std::size_t>(mesh.voxelCount()), 0),
      primaryOf_(static_cast<std::size_t>(mesh.voxelCount()), -1)
{
    dualNeighbours_[&dualRoot_]; // the root starts with no neighbours
}

std::uint8_t VoxelMeshCutter::faceBit(Axis axis, int dir)
{
    return static_cast<std::uint8_t>(1u << (2 * static_cast<int>(axis) + (dir > 0 ? 1 : 0)));
}

bool VoxelMeshCutter::isLinked(VoxelId id, Axis axis, int dir) const
{
    assert(mesh_.isValid(id));
    return mesh_.neighbour(id, axis, dir) != EMPTY_VOXEL &&
           !(cutFaces_[static_cast<std::size_t>(id)] & faceBit(axis, dir));
}

bool VoxelMeshCutter::canCut(VoxelId id, Axis axis) const
{
    if (!mesh_.isValid(id))
        throw std::invalid_argument("VoxelMeshCutter::canCut: invalid voxel " + std::to_string(id));
    const int a = static_cast<int>(axis);
    if (a < 0 || a > 2)
        throw std::invalid_argument("VoxelMeshCutter::canCut: invalid axis " + std::to_string(a));
    // The cut separates the voxel from its +axis neighbour: there must be one,
    // still linked.
    if (!isLinked(id, axis, +1))
        return false;
    const unsigned others = 7u & ~(1u << a);
    return (visibility_[static_cast<std::size_t>(id)] & others) == others;
}

MeshRegion& VoxelMeshCutter::dualRegionOf(VoxelId id) const
{
    assert(mesh_.isValid(id));
    return *dualRegionOf_[static_cast<std::size_t>(id)];
}

const VoxelMeshCutter::RegionSet& VoxelMeshCutter::dualNeighbours(const MeshRegion& region) const
{
    const auto it = dualNeighbours_.find(&region);
    if (it == dualNeighbours_.end())
        throw std::invalid_argument("VoxelMeshCutter::dualNeighbours: not a dual region");
    return it->second;
}

VoxelField<std::int32_t> VoxelMeshCutter::dualRegionField()
{
    VoxelField<std::int32_t> field(mesh_, -1);
    const std::vector<MeshRegion*> regions = dualRegions();
    for (std::size_t r = 0; r < regions.size(); ++r)
        for (const VoxelId v : regions[r]->voxels())
            field(mesh_.position(v)) = static_cast<std::int32_t>(r);
    return field;
}

QuadMesh::PointId VoxelMeshCutter::cornerPoint(const Index3& c)
{
    auto [it, inserted] = cornerPoints_.try_emplace(mesh_.cornerIndex(c), 0);
    if (inserted)
        it->second = cuts_.addPoint(mesh_.cornerPosition(c));
    return it->second;
}

void VoxelMeshCutter::addCutFace(VoxelId low, Axis axis)
{
    // The face on the +axis side of `low`: its normal points along +axis.
    const auto corners = VoxelMesh::faceCorners(mesh_.position(low), axis, +1);
    cuts_.addQuad({cornerPoint(corners[0]), cornerPoint(corners[1]), cornerPoint(corners[2]),
                   cornerPoint(corners[3])},
                  cutCount_);
}

std::vector<MeshRegion*> VoxelMeshCutter::dualRegions()
{
    std::vector<MeshRegion*> result;
    std::vector<MeshRegion*> stack{&dualRoot_};
    while (!stack.empty())
    {
        MeshRegion* r = stack.back();
        stack.pop_back();
        if (r->isLeaf())
        {
            result.push_back(r);
            continue;
        }
        for (auto it = r->children().rbegin(); it != r->children().rend(); ++it)
            stack.push_back(it->get());
    }
    return result;
}

void VoxelMeshCutter::cut(VoxelId seed, Axis axis)
{
    // --- Checks on the input ------------------------------------------------
    if (!mesh_.isValid(seed))
        throw std::invalid_argument("VoxelMeshCutter::cut: invalid seed voxel " +
                                    std::to_string(seed));
    const int a = static_cast<int>(axis);
    if (a < 0 || a > 2)
        throw std::invalid_argument("VoxelMeshCutter::cut: invalid axis " + std::to_string(a));

    const std::string where = "cut at voxel " + std::to_string(seed) + " along " + axisName(axis);

    // Nothing below changes the cutter until every check has passed.

    // --- 1. Cut surface: 2D flood in the plane normal to `axis` -------------
    const AxisMask planeMask = AxisMask::All & static_cast<AxisMask>(~static_cast<unsigned>(toMask(axis)));
    Flooder<VoxelMesh> flooder(mesh_);
    flooder.setNeighbourhood(voxelNeighbourhood(Connectivity::Face, planeMask));
    const std::vector<VoxelId> surface = flooder.flood(seed);

    // --- 2. Links to cut, grouped by dual region ----------------------------
    // A surface voxel's still-linked +axis neighbour is in the same region
    // (voxels of different dual regions are never linked).
    std::vector<char> pendingCut(static_cast<std::size_t>(mesh_.voxelCount()), 0); // +axis link
    std::vector<Split> splits;
    std::unordered_map<const MeshRegion*, std::size_t> splitIndex;

    for (const VoxelId v : surface)
    {
        if (!isLinked(v, axis, +1))
            continue;
        const VoxelId n = mesh_.neighbour(v, axis, +1);
        MeshRegion* region = dualRegionOf_[static_cast<std::size_t>(v)];
        assert(region == dualRegionOf_[static_cast<std::size_t>(n)]);

        auto [it, inserted] = splitIndex.try_emplace(region, splits.size());
        if (inserted)
            splits.push_back(Split{region, {}, {}, {}, {}});
        splits[it->second].lowSeeds.push_back(v);
        splits[it->second].highSeeds.push_back(n);
        pendingCut[static_cast<std::size_t>(v)] = 1;
    }

    if (splits.empty())
        throw CutError(where + ": no link to cut (mesh boundary or already cut)");

    // --- 3. Split each region, as if the pending links were cut -------------
    const MeshRegion* current = nullptr;
    flooder.setNeighbourhood(
        [&](const VoxelMesh& mesh, VoxelId id, const std::function<void(VoxelId)>& visit) {
            mesh.forEachNeighbour(id, [&](VoxelId n, const Index3& offset) {
                const auto [faceAxis, dir] = faceOf(offset);
                if (!isLinked(id, faceAxis, dir))
                    return;
                if (faceAxis == axis &&
                    pendingCut[static_cast<std::size_t>(dir > 0 ? id : n)])
                    return;
                visit(n);
            });
        });
    flooder.setFilter(
        [&](VoxelId to) { return dualRegionOf_[static_cast<std::size_t>(to)] == current; });

    std::vector<char> inLow(static_cast<std::size_t>(mesh_.voxelCount()), 0);
    for (Split& s : splits)
    {
        current = s.region;
        s.low = flooder.flood(s.lowSeeds);
        for (const VoxelId v : s.low)
            inLow[static_cast<std::size_t>(v)] = 1;

        s.high = flooder.flood(s.highSeeds);
        for (const VoxelId v : s.high)
            if (inLow[static_cast<std::size_t>(v)])
                throw CutError(where + ": a dual region of " + std::to_string(s.region->size()) +
                               " voxels stays connected around the cut");

        // Every voxel connects to a cut link (the region was connected), so
        // both sides together must cover it.
        if (s.low.size() + s.high.size() != s.region->size())
            throw std::logic_error(where + ": split sides do not cover their region");
    }

    // --- Commit -------------------------------------------------------------
    for (const Split& s : splits)
        for (std::size_t i = 0; i < s.lowSeeds.size(); ++i)
        {
            cutFaces_[static_cast<std::size_t>(s.lowSeeds[i])] |= faceBit(axis, +1);
            cutFaces_[static_cast<std::size_t>(s.highSeeds[i])] |= faceBit(axis, -1);
            addCutFace(s.lowSeeds[i], axis);
        }

    std::vector<MeshRegion*> created;
    for (Split& s : splits)
    {
        for (std::vector<VoxelId>* side : {&s.low, &s.high})
        {
            MeshRegion& child = s.region->addChild(std::move(*side));
            for (const VoxelId v : child.voxels())
                dualRegionOf_[static_cast<std::size_t>(v)] = &child;
            created.push_back(&child);
        }

        // The split region is no longer a dual region (leaf).
        for (MeshRegion* n : dualNeighbours_[s.region])
            dualNeighbours_[n].erase(s.region);
        dualNeighbours_.erase(s.region);
    }

    // --- 4. Adjacency of the new dual regions -------------------------------
    for (MeshRegion* child : created)
    {
        RegionSet& adjacent = dualNeighbours_[child];
        for (const VoxelId v : child->voxels())
            mesh_.forEachNeighbour(v, [&](VoxelId n) {
                MeshRegion* other = dualRegionOf_[static_cast<std::size_t>(n)];
                if (other != child)
                {
                    adjacent.insert(other);
                    dualNeighbours_[other].insert(child);
                }
            });
    }

    // --- 5. Visibility along `axis` ----------------------------------------
    const std::uint8_t visibleBit = static_cast<std::uint8_t>(1u << a);
    for (const VoxelId v : surface)
    {
        visibility_[static_cast<std::size_t>(v)] |= visibleBit;
        for (const int dir : {-1, +1})
            for (VoxelId n = mesh_.neighbour(v, axis, dir);
                 n != EMPTY_VOXEL && !(visibility_[static_cast<std::size_t>(n)] & visibleBit);
                 n = mesh_.neighbour(n, axis, dir))
                visibility_[static_cast<std::size_t>(n)] |= visibleBit;
    }

    ++cutCount_;
    cutAxes_.push_back(axis);

    // Primary regions described the old dual regions: rebuild them. The cut
    // itself has succeeded whatever happens here.
    primaryRegions_.clear();
    primaryEdges_.clear();
    nodes_.clear();
    std::fill(primaryOf_.begin(), primaryOf_.end(), -1);
    try
    {
        computePrimaryRegions();
    }
    catch (const PrimaryRegionError& e)
    {
        primaryRegionError_ = e.what();
    }
}

std::string VoxelMeshCutter::dualStructureError() const
{
    if (!primaryRegionError_.empty())
        return "primary regions failed: " + primaryRegionError_;
    if (primaryRegions_.empty())
        return "no primary region (no box of 8 dual regions)";
    if (unclaimedVoxels_ > 0)
        return std::to_string(unclaimedVoxels_) +
               " voxel(s) claimed by no box (a dual region, or a piece of one, is a corner of no box)";
    return {};
}

void VoxelMeshCutter::cutValid(const std::vector<PlannedCut>& cuts)
{
    // Everything cut() changes, to put it back. Cuts only add children to
    // the current leaves, so clearing those children restores the tree.
    const std::vector<MeshRegion*> leaves = dualRegions();
    auto dualRegionOf = dualRegionOf_;
    auto cutFaces = cutFaces_;
    auto visibility = visibility_;
    auto dualNeighbours = dualNeighbours_;
    QuadMesh cutQuads = cuts_;
    auto cornerPoints = cornerPoints_;
    const int cutCount = cutCount_;
    auto cutAxes = cutAxes_;
    auto primaryRegions = std::move(primaryRegions_);
    auto primaryEdges = primaryEdges_;
    auto primaryOf = primaryOf_;
    auto nodes = nodes_;
    auto primaryRegionError = primaryRegionError_;
    const std::size_t unclaimed = unclaimedVoxels_;
    primaryRegions_.clear();

    auto restore = [&] {
        dualNeighbours_ = std::move(dualNeighbours);
        for (MeshRegion* leaf : leaves)
            leaf->clearChildren();
        dualRegionOf_ = std::move(dualRegionOf);
        cutFaces_ = std::move(cutFaces);
        visibility_ = std::move(visibility);
        cuts_ = std::move(cutQuads);
        cornerPoints_ = std::move(cornerPoints);
        cutCount_ = cutCount;
        cutAxes_ = std::move(cutAxes);
        primaryRegions_ = std::move(primaryRegions);
        primaryEdges_ = std::move(primaryEdges);
        primaryOf_ = std::move(primaryOf);
        nodes_ = std::move(nodes);
        primaryRegionError_ = std::move(primaryRegionError);
        unclaimedVoxels_ = unclaimed;
    };

    try
    {
        for (const PlannedCut& c : cuts)
            cut(c.seed, c.axis);
        const std::string why = dualStructureError();
        if (!why.empty())
            throw InvalidCutError("invalid dual structure after the cut(s): " + why);
    }
    catch (...)
    {
        restore();
        throw;
    }
}

// =============================================================================
// Primary regions
// =============================================================================

namespace
{

/// Sorted intersection of sorted index lists.
std::vector<int> intersect(const std::vector<int>& a, const std::vector<int>& b)
{
    std::vector<int> out;
    std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(out));
    return out;
}

void sortUnique(std::vector<int>& v)
{
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
}

} // namespace

void VoxelMeshCutter::setSharpEdgeBonus(double bonus)
{
    if (!(bonus >= 0.0 && bonus < 1.0))
        throw std::invalid_argument("VoxelMeshCutter::setSharpEdgeBonus: bonus must be in [0, 1)");
    sharpEdgeBonus_ = bonus;
}

void VoxelMeshCutter::computePrimaryRegions()
{
    using Index = VoxelMesh::Index;

    const std::vector<MeshRegion*> duals = dualRegions();
    const int dualCount = static_cast<int>(duals.size());
    const std::size_t voxelCount = static_cast<std::size_t>(mesh_.voxelCount());

    std::unordered_map<const MeshRegion*, int> indexOf;
    for (int d = 0; d < dualCount; ++d)
        indexOf[duals[static_cast<std::size_t>(d)]] = d;

    // Nothing below changes the cutter until every check has passed.

    // --- Bounding boxes, parents / children, nodes ------------------------------
    std::vector<DualInfo> infos;
    infos.reserve(duals.size());
    for (const MeshRegion* d : duals)
        infos.push_back(dualInfo(*d));

    // Children along each axis, as sorted dual indices.
    std::array<std::vector<std::vector<int>>, 3> children;
    for (int a = 0; a < 3; ++a)
    {
        children[a].resize(duals.size());
        for (std::size_t d = 0; d < duals.size(); ++d)
        {
            for (MeshRegion* c : infos[d].children[static_cast<std::size_t>(a)])
                children[a][d].push_back(indexOf.at(c));
            sortUnique(children[a][d]);
        }
    }
    auto ch = [&](int d, int a) -> const std::vector<int>& {
        return children[a][static_cast<std::size_t>(d)];
    };

    // --- 1. Boxes -------------------------------------------------------------
    // Corner c = dx + 2 dy + 4 dz.
    std::vector<std::array<int, 8>> boxes;
    for (int r = 0; r < dualCount; ++r)
        for (const int A : ch(r, 0))
            for (const int B : ch(r, 1))
                for (const int C : ch(r, 2))
                    for (const int AB : intersect(ch(A, 1), ch(B, 0)))
                        for (const int AC : intersect(ch(A, 2), ch(C, 0)))
                            for (const int BC : intersect(ch(B, 2), ch(C, 1)))
                                for (const int ABC :
                                     intersect(intersect(ch(AB, 2), ch(AC, 1)), ch(BC, 0)))
                                {
                                    std::array<int, 8> box{r, A, B, AB, C, AC, BC, ABC};
                                    std::array<int, 8> sorted = box;
                                    std::sort(sorted.begin(), sorted.end());
                                    if (std::adjacent_find(sorted.begin(), sorted.end()) ==
                                        sorted.end())
                                        boxes.push_back(box);
                                }

    // Which box claims each corner position of each dual region.
    std::vector<std::array<int, 8>> claims(duals.size());
    for (auto& c : claims)
        c.fill(-1);
    for (int b = 0; b < static_cast<int>(boxes.size()); ++b)
        for (int c = 0; c < 8; ++c)
        {
            int& claim = claims[static_cast<std::size_t>(boxes[static_cast<std::size_t>(b)][c])][c];
            if (claim != -1)
                throw PrimaryRegionError(
                    "dual region " + std::to_string(boxes[static_cast<std::size_t>(b)][c]) +
                    " is corner " + std::to_string(c) + " of two boxes (" +
                    std::to_string(claim) + " and " + std::to_string(b) + ")");
            claim = b;
        }

    // --- 2. Split dual regions and give the pieces to their boxes -------------
    std::vector<std::int32_t> primaryOf(voxelCount, -1);
    std::vector<std::vector<VoxelId>> boxVoxels(boxes.size());
    for (int d = 0; d < dualCount; ++d)
    {
        const std::size_t i = static_cast<std::size_t>(d);
        bool has[3][2] = {};
        for (int c = 0; c < 8; ++c)
            if (claims[i][c] != -1)
                for (int a = 0; a < 3; ++a)
                    has[a][(c >> a) & 1] = true;

        for (const VoxelId v : duals[i]->voxels())
        {
            const Index3& p = mesh_.position(v);
            int corner = 0;
            for (int a = 0; a < 3; ++a)
            {
                // Split through the node: the lower half (cells below the
                // node's plane) -> boxes on the parent side, where this region
                // is the +side corner (bit 1). The node touches both halves.
                const int bit = (has[a][0] && has[a][1]) ? (p[a] < infos[i].node[a] ? 1 : 0)
                                                         : (has[a][1] ? 1 : 0);
                corner |= bit << a;
            }
            const int b = claims[i][corner];
            if (b != -1)
            {
                primaryOf[static_cast<std::size_t>(v)] = b;
                boxVoxels[static_cast<std::size_t>(b)].push_back(v);
            }
        }
    }

    const auto unclaimed = static_cast<std::size_t>(std::count(primaryOf.begin(), primaryOf.end(), -1));

    // --- 2b. Leftovers: flood the claimed voxels into the unclaimed ones -------
    // First within each dual region (a piece of a split region no box claims
    // joins the box of a neighbouring piece), then across dual regions (a
    // whole region that is a corner of no box joins the primary region
    // reaching it first). Breadth first from every claimed voxel at once, in
    // voxel order; voxels no primary region can reach stay in none.
    for (const bool sameDual : {true, false})
    {
        std::queue<VoxelId> pending;
        for (VoxelId v = 0; v < static_cast<VoxelId>(voxelCount); ++v)
            if (primaryOf[static_cast<std::size_t>(v)] != -1)
                pending.push(v);
        while (!pending.empty())
        {
            const VoxelId v = pending.front();
            pending.pop();
            const std::int32_t b = primaryOf[static_cast<std::size_t>(v)];
            mesh_.forEachNeighbour(v, [&](VoxelId n) {
                const auto ni = static_cast<std::size_t>(n);
                if (primaryOf[ni] != -1)
                    return;
                if (sameDual && dualRegionOf_[ni] != dualRegionOf_[static_cast<std::size_t>(v)])
                    return;
                primaryOf[ni] = b;
                boxVoxels[static_cast<std::size_t>(b)].push_back(n);
                pending.push(n);
            });
        }
    }

    // --- 3. Nodes (from dualInfo) -----------------------------------------------
    std::vector<Index3> nodes(duals.size());
    for (std::size_t d = 0; d < duals.size(); ++d)
        nodes[d] = infos[d].node;

    // --- 4. Check: each node is in every primary region of its dual region ------
    auto inPrimary = [&](const Index3& node, int b) {
        for (int c = 0; c < 8; ++c)
        {
            const Index3 cell = node - Index3(c & 1, (c >> 1) & 1, (c >> 2) & 1);
            if (!mesh_.contains(cell))
                continue;
            const VoxelId v = mesh_.id(cell);
            if (v != EMPTY_VOXEL && primaryOf[static_cast<std::size_t>(v)] == b)
                return true;
        }
        return false;
    };
    for (int b = 0; b < static_cast<int>(boxes.size()); ++b)
        for (int c = 0; c < 8; ++c)
        {
            const int d = boxes[static_cast<std::size_t>(b)][c];
            const Index3& n = nodes[static_cast<std::size_t>(d)];
            if (!inPrimary(n, b))
                throw PrimaryRegionError(
                    "node (" + std::to_string(n[0]) + ", " + std::to_string(n[1]) + ", " +
                    std::to_string(n[2]) + ") of dual region " + std::to_string(d) +
                    " is not in primary region " + std::to_string(b) + ", which contains it");
        }

    // --- Primary regions (committed at the end) ---------------------------------
    const std::size_t boxCount = boxes.size();
    std::vector<PrimaryRegion> primaries(boxCount);
    for (std::size_t b = 0; b < boxCount; ++b)
    {
        primaries[b].region = std::make_unique<MeshRegion>(mesh_, std::move(boxVoxels[b]));
        for (int c = 0; c < 8; ++c)
            primaries[b].duals[static_cast<std::size_t>(c)] =
                duals[static_cast<std::size_t>(boxes[b][c])];
    }

    // --- 5. Edges ---------------------------------------------------------------
    // One edge per pair of neighbouring box corners, shared between boxes.
    std::vector<PrimaryEdge> edges;
    std::vector<std::array<int, 2>> edgeDuals;
    std::map<std::pair<int, int>, int> edgeOf;
    for (std::size_t b = 0; b < boxCount; ++b)
        for (int k = 0; k < 12; ++k)
        {
            const int a = boxEdgeAxis(k);
            const int d0 = boxes[b][boxEdgeCorner(k)];
            const int d1 = boxes[b][boxEdgeCorner(k) | (1 << a)];
            const auto [it, inserted] = edgeOf.try_emplace({d0, d1}, static_cast<int>(edges.size()));
            if (inserted)
            {
                PrimaryEdge e;
                e.duals = {duals[static_cast<std::size_t>(d0)], duals[static_cast<std::size_t>(d1)]};
                e.axis = static_cast<Axis>(a);
                edges.push_back(std::move(e));
                edgeDuals.push_back({d0, d1});
            }
            edges[static_cast<std::size_t>(it->second)].primaries.push_back(static_cast<int>(b));
            primaries[b].edges[static_cast<std::size_t>(k)] = it->second;
        }

    auto primaryOfCell = [&](const Index3& cell) -> int {
        if (!mesh_.contains(cell))
            return -1;
        const VoxelId v = mesh_.id(cell);
        return v == EMPTY_VOXEL ? -1 : primaryOf[static_cast<std::size_t>(v)];
    };

    // Whether grid edge (c, c + e_a) lies on the boundary between all the
    // primary regions in `sharing`: each owns 1 to 3 of the 4 voxels around it.
    auto onBoundary = [&](const Index3& c, int a, const std::vector<int>& sharing) {
        std::array<int, 4> around;
        int n = 0;
        for (int u = 0; u < 2; ++u)
            for (int w = 0; w < 2; ++w)
            {
                Index3 cell = c;
                cell[(a + 1) % 3] -= u;
                cell[(a + 2) % 3] -= w;
                around[static_cast<std::size_t>(n++)] = primaryOfCell(cell);
            }
        for (const int p : sharing)
        {
            const auto owned = std::count(around.begin(), around.end(), p);
            if (owned == 0 || owned == 4)
                return false;
        }
        return true;
    };
    // Cheapest path: 1 per grid edge, a little less along sharp edges of the
    // mesh's surface, so that among paths of similar length the one
    // following the surface's creases wins.
    auto gridEdgeCost = [&](Index i, Index j, const std::vector<int>& sharing) {
        const Index3 ci = mesh_.cornerFromIndex(i), cj = mesh_.cornerFromIndex(j);
        int a = 0;
        while (ci[a] == cj[a])
            ++a;
        const Index3 lo = ci.min(cj);
        if (!onBoundary(lo, a, sharing))
            return -1.0; // forbidden
        return mesh_.isSharpEdge(lo, static_cast<Axis>(a)) ? 1.0 - sharpEdgeBonus_ : 1.0;
    };

    const VoxelCornerGraph cornerGraph{mesh_};
    for (std::size_t e = 0; e < edges.size(); ++e)
    {
        PrimaryEdge& edge = edges[e];
        const int d0 = edgeDuals[e][0], d1 = edgeDuals[e][1];
        const Index from = mesh_.cornerIndex(nodes[static_cast<std::size_t>(d0)]);
        const Index to = mesh_.cornerIndex(nodes[static_cast<std::size_t>(d1)]);
        const std::string what = "edge between the nodes of dual regions " + std::to_string(d0) +
                                 " and " + std::to_string(d1);
        if (from == to)
            throw PrimaryRegionError(what + ": both nodes are the same grid corner");

        edge.path = shortestPath(cornerGraph, from, to, [&](Index i, Index j) {
            return gridEdgeCost(i, j, edge.primaries);
        });
        if (edge.path.empty())
            throw PrimaryRegionError(what + ": no path along the boundary between their " +
                                     std::to_string(edge.primaries.size()) +
                                     " primary region(s)");
    }

    // --- 6. Sides: split each skin along the edge paths -------------------------
    const std::uint64_t cornerCount = static_cast<std::uint64_t>(mesh_.cornerCount());
    auto gridEdgeKey = [&](Index i, Index j) {
        if (i > j)
            std::swap(i, j);
        return static_cast<std::uint64_t>(i) * cornerCount + static_cast<std::uint64_t>(j);
    };

    for (std::size_t b = 0; b < boxCount; ++b)
    {
        PrimaryRegion& primary = primaries[b];
        const MeshRegionBoundaries& skin = primary.region->boundaries();
        using QuadId = QuadMesh::QuadId;
        using PointId = QuadMesh::PointId;

        // Grid edges of this box's 12 paths -> box edge k.
        std::unordered_map<std::uint64_t, int> pathEdge;
        for (int k = 0; k < 12; ++k)
        {
            const auto& path = edges[static_cast<std::size_t>(primary.edges[static_cast<std::size_t>(k)])].path;
            for (std::size_t i = 0; i + 1 < path.size(); ++i)
                pathEdge.emplace(gridEdgeKey(path[i], path[i + 1]), k);
        }
        auto pathEdgeOf = [&](PointId p, PointId q) {
            const auto it = pathEdge.find(gridEdgeKey(skin.pointCorner(p), skin.pointCorner(q)));
            return it == pathEdge.end() ? -1 : it->second;
        };

        // The axis-aligned side a quad faces, from its normal.
        auto quadSide = [&](QuadId q) {
            const QuadMesh::Quad& quad = skin.quad(q);
            const Eigen::Vector3d normal = (skin.point(quad[1]) - skin.point(quad[0]))
                                               .cross(skin.point(quad[3]) - skin.point(quad[0]));
            Eigen::Index a;
            normal.cwiseAbs().maxCoeff(&a);
            return static_cast<int>(2 * a + (normal[a] > 0 ? 1 : 0));
        };

        const QuadMeshAdjacency adjacency(skin);
        Flooder<QuadMeshAdjacency> quadFlooder(adjacency);
        quadFlooder.setNeighbourhood([&](const QuadMeshAdjacency& adj, QuadId q,
                                         const std::function<void(QuadId)>& visit) {
            adj.forEachNeighbour(q, [&](QuadId n, PointId p, PointId r) {
                if (pathEdgeOf(p, r) == -1)
                    visit(n);
            });
        });

        primary.skinFaces.assign(skin.quadCount(), XMinus);
        std::vector<char> done(skin.quadCount(), 0);
        for (QuadId q0 = 0; q0 < static_cast<QuadId>(skin.quadCount()); ++q0)
        {
            if (done[static_cast<std::size_t>(q0)])
                continue;
            const std::vector<QuadId> patch = quadFlooder.flood(q0);

            // Box edges bordering the patch, and its quads' sides.
            std::array<bool, 12> borders{};
            std::array<int, 6> votes{};
            for (const QuadId q : patch)
            {
                for (int e = 0; e < 4; ++e)
                {
                    const auto [p, r] = adjacency.edge(q, e);
                    const int k = pathEdgeOf(p, r);
                    if (k != -1)
                        borders[static_cast<std::size_t>(k)] = true;
                }
                ++votes[static_cast<std::size_t>(quadSide(q))];
            }

            // The side whose 4 edges best match; ties go to the normals.
            int best = 0, bestScore = -1, bestVotes = -1;
            for (int f = 0; f < 6; ++f)
            {
                const int a = f / 2, side = f % 2;
                int score = 0;
                for (int k = 0; k < 12; ++k)
                    if (borders[static_cast<std::size_t>(k)] && boxEdgeAxis(k) != a &&
                        ((boxEdgeCorner(k) >> a) & 1) == side)
                        ++score;
                const int v = votes[static_cast<std::size_t>(f)];
                if (score > bestScore || (score == bestScore && v > bestVotes))
                {
                    best = f;
                    bestScore = score;
                    bestVotes = v;
                }
            }
            for (const QuadId q : patch)
            {
                primary.skinFaces[static_cast<std::size_t>(q)] = static_cast<Face>(best);
                done[static_cast<std::size_t>(q)] = 1;
            }
        }
    }

    // --- Commit -----------------------------------------------------------------
    std::unordered_map<const MeshRegion*, Index3> nodeMap;
    for (int d = 0; d < dualCount; ++d)
        nodeMap.emplace(duals[static_cast<std::size_t>(d)], nodes[static_cast<std::size_t>(d)]);

    primaryRegions_ = std::move(primaries);
    primaryEdges_ = std::move(edges);
    primaryOf_ = std::move(primaryOf);
    unclaimedVoxels_ = unclaimed;
    nodes_ = std::move(nodeMap);
    primaryRegionError_.clear();
}

VoxelMeshCutter::DualInfo VoxelMeshCutter::dualInfo(const MeshRegion& dual) const
{
    using Index = VoxelMesh::Index;
    if (dualNeighbours_.find(&dual) == dualNeighbours_.end())
        throw std::invalid_argument("VoxelMeshCutter::dualInfo: not a dual region");

    DualInfo info;
    info.lo = Index3::Constant(std::numeric_limits<Index>::max());
    info.hi = Index3::Constant(std::numeric_limits<Index>::min());
    for (const VoxelId v : dual.voxels())
    {
        info.lo = info.lo.min(mesh_.position(v));
        info.hi = info.hi.max(mesh_.position(v) + 1);
        for (int a = 0; a < 3; ++a)
            for (const int dir : {-1, +1})
            {
                const VoxelId n = mesh_.neighbour(v, static_cast<Axis>(a), dir);
                if (n == EMPTY_VOXEL)
                    continue;
                MeshRegion* other = dualRegionOf_[static_cast<std::size_t>(n)];
                if (other != &dual)
                    (dir > 0 ? info.children : info.parents)[static_cast<std::size_t>(a)].insert(other);
            }
    }
    info.middle = (info.lo + info.hi) / 2;

    // On each axis: middle with both a parent and a child (or neither),
    // otherwise the side away from the one it has.
    for (int a = 0; a < 3; ++a)
    {
        const bool hasChild = !info.children[static_cast<std::size_t>(a)].empty();
        const bool hasParent = !info.parents[static_cast<std::size_t>(a)].empty();
        info.target[a] = hasChild == hasParent ? info.middle[a]
                         : hasChild            ? info.lo[a]
                                               : info.hi[a];
    }

    // Axes where the region may be split through its node (it has a parent
    // and a child there). The node must touch the region in every
    // combination of sides of those axes, so that it is in every piece.
    unsigned splitAxes = 0;
    for (int a = 0; a < 3; ++a)
        if (!info.children[static_cast<std::size_t>(a)].empty() &&
            !info.parents[static_cast<std::size_t>(a)].empty())
            splitAxes |= 1u << a;
    auto touchesEveryPiece = [&](const Index3& corner) {
        // Bit s of `pieces`: a region cell around the corner on sides s
        // (bit a of s: 1 for the cell above the corner along a).
        std::uint8_t pieces = 0;
        for (int c = 0; c < 8; ++c)
        {
            const Index3 cell = corner - Index3(c & 1, (c >> 1) & 1, (c >> 2) & 1);
            if (!mesh_.contains(cell))
                continue;
            const VoxelId v = mesh_.id(cell);
            if (v == EMPTY_VOXEL || dualRegionOf_[static_cast<std::size_t>(v)] != &dual)
                continue;
            pieces |= static_cast<std::uint8_t>(1u << ((~static_cast<unsigned>(c) & 7u) & splitAxes));
        }
        for (unsigned s = 0; s < 8; ++s)
            if ((s & ~splitAxes) == 0 && !(pieces & (1u << s)))
                return false;
        return true;
    };

    // Closest corner to the target among those touching every piece; if
    // there is none, the closest corner (computePrimaryRegions() then reports
    // the node).
    Index best = std::numeric_limits<Index>::max(), bestFallback = best;
    Index3 fallback = info.target;
    bool found = false;
    info.node = info.target;
    for (const VoxelId v : dual.voxels())
        for (int c = 0; c < 8; ++c)
        {
            const Index3 corner = mesh_.position(v) + Index3(c & 1, (c >> 1) & 1, (c >> 2) & 1);
            const Index dist = (corner - info.target).square().sum();
            if (dist < bestFallback)
            {
                bestFallback = dist;
                fallback = corner;
            }
            if (dist < best && touchesEveryPiece(corner))
            {
                best = dist;
                info.node = corner;
                found = true;
            }
        }
    if (!found)
        info.node = fallback;
    return info;
}

const VoxelMesh::Index3& VoxelMeshCutter::node(const MeshRegion& dual) const
{
    const auto it = nodes_.find(&dual);
    if (it == nodes_.end())
        throw std::invalid_argument(
            "VoxelMeshCutter::node: no node for this region (not a dual region, or "
            "computePrimaryRegions() not called since the last cut)");
    return it->second;
}

std::vector<VoxelMeshCutter::Index3> VoxelMeshCutter::primaryRegionCoordinates() const
{
    using Face = std::array<const MeshRegion*, 4>;
    const std::size_t n = primaryRegions_.size();

    // Side of region p along axis a, low (high = false) or high: its 4 duals.
    auto side = [&](std::size_t p, int a, bool high) {
        Face f{};
        int k = 0;
        for (int c = 0; c < 8; ++c)
            if (((c >> a) & 1) == (high ? 1 : 0))
                f[static_cast<std::size_t>(k++)] = primaryRegions_[p].duals[static_cast<std::size_t>(c)];
        return f;
    };
    // Per axis: low side -> region, high side -> region.
    std::array<std::map<Face, std::size_t>, 3> lowSide, highSide;
    for (std::size_t p = 0; p < n; ++p)
        for (int a = 0; a < 3; ++a)
        {
            lowSide[static_cast<std::size_t>(a)].emplace(side(p, a, false), p);
            highSide[static_cast<std::size_t>(a)].emplace(side(p, a, true), p);
        }

    std::vector<Index3> coords(n, Index3::Zero());
    std::vector<char> placed(n, 0);
    VoxelMesh::Index nextX = 0; // where the next group starts along X
    for (std::size_t root = 0; root < n; ++root)
    {
        if (placed[root])
            continue;
        std::vector<std::size_t> group{root};
        placed[root] = 1;
        for (std::size_t i = 0; i < group.size(); ++i)
        {
            const std::size_t p = group[i];
            for (int a = 0; a < 3; ++a)
            {
                // +a neighbour: its low side is p's high side, and the
                // other way round for -a.
                for (const int dir : {+1, -1})
                {
                    const auto& sides = dir > 0 ? lowSide[static_cast<std::size_t>(a)]
                                                : highSide[static_cast<std::size_t>(a)];
                    const auto it = sides.find(side(p, a, dir > 0));
                    if (it == sides.end() || placed[it->second])
                        continue;
                    placed[it->second] = 1;
                    coords[it->second] = coords[p];
                    coords[it->second][a] += dir;
                    group.push_back(it->second);
                }
            }
        }
        // Move the group so that its lowest X is nextX.
        VoxelMesh::Index minX = coords[root][0], maxX = coords[root][0];
        for (const std::size_t p : group)
        {
            minX = std::min(minX, coords[p][0]);
            maxX = std::max(maxX, coords[p][0]);
        }
        for (const std::size_t p : group)
            coords[p][0] += nextX - minX;
        nextX += maxX - minX + 2;
    }
    return coords;
}

VoxelField<std::int32_t> VoxelMeshCutter::primaryRegionField() const
{
    VoxelField<std::int32_t> field(mesh_, -1);
    for (VoxelId v = 0; v < mesh_.voxelCount(); ++v)
        field(mesh_.position(v)) = primaryOf_[static_cast<std::size_t>(v)];
    return field;
}
