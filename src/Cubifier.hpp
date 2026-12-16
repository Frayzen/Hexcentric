#pragma once

#include "VoxelMeshCutter.hpp"

#include <Eigen/Core>
#include <Eigen/Sparse>

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

/// The parametrization of a primary region could not be computed.
struct CubifierError : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

/// Maps a primary region onto the unit cube [0, 1]^3: its parametric space.
///
/// The region's voxels make a hexahedral mesh whose nodes are grid corners.
/// Each node gets parametric coordinates (u, v, w):
///
/// 1. Corners: the node of the dual region at box corner c goes to the cube
///    corner (c & 1, (c >> 1) & 1, (c >> 2) & 1).
/// 2. Edges: the nodes along each of the 12 edge paths are spread evenly on
///    the matching cube edge.
/// 3. Sides: each skin quad belongs to a box side (VoxelMeshCutter::Face);
///    side 2 * a + s fixes coordinate a of its nodes to s.
/// 4. Surface: the remaining surface coordinates are harmonic on the skin
///    (Q1 Laplacian over the skin quads, one solve per coordinate).
/// 5. Volume: with the whole surface fixed, interior coordinates are harmonic
///    in the volume (Q1 Laplacian over the voxels, one solve per coordinate).
///
/// Constraints are applied in that order; a constraint on a coordinate that
/// is already fixed is ignored and counted in conflicts() if it disagrees.
///
/// The cutter (and its mesh) must outlive the Cubifier, and keep its primary
/// regions unchanged.
class Cubifier
{
public:
    using Index = VoxelMesh::Index;
    using Vec3 = Eigen::Vector3d;
    using Hex = std::array<int, 8>; // local node ids, VTK_HEXAHEDRON order

    /// What fixed a node's coordinates.
    enum NodeKind : std::uint8_t
    {
        Interior = 0, // solved in the volume
        Surface = 1,  // on the skin, solved on the surface (or fixed by a side)
        EdgeNode = 2, // on an edge path
        Corner = 3,   // a box corner (dual region node)
    };

    /// Parametrizes primary region `primary` of `cutter`. Throws
    /// std::out_of_range for a bad index and CubifierError if the
    /// constraints are not on the region or a solve fails.
    Cubifier(const VoxelMeshCutter& cutter, std::size_t primary);

    const VoxelMeshCutter& cutter() const { return cutter_; }
    std::size_t primaryIndex() const { return primary_; }

    // --- The region's hexahedral mesh ---------------------------------------

    std::size_t nodeCount() const { return corners_.size(); }
    /// Grid corner (VoxelMesh::cornerIndex) of each node.
    const std::vector<Index>& nodeCorners() const { return corners_; }
    /// World-space position of each node.
    Vec3 nodePosition(int node) const;
    /// One hexahedron per voxel of the region, in the region's voxel order.
    const std::vector<Hex>& hexes() const { return hexes_; }
    const std::vector<VoxelId>& hexVoxels() const { return hexVoxels_; }

    // --- The parametrization --------------------------------------------------

    /// (u, v, w) of each node, in [0, 1]^3.
    const std::vector<Vec3>& parametric() const { return uvw_; }
    const std::vector<NodeKind>& nodeKinds() const { return kinds_; }

    /// Constraints ignored because they disagreed with an earlier one.
    int conflicts() const { return conflicts_; }

    /// Per hexahedron: determinant of the Jacobian of the map from world
    /// space to parametric space at its center, scaled by the hexahedron's
    /// volume. Positive for a valid map; <= 0 means the hexahedron is
    /// inverted (or flat) in parametric space.
    const std::vector<double>& jacobians() const { return jacobians_; }
    /// Number of hexahedra with jacobians() <= 0.
    int invertedCount() const;

    /// Per hexahedron, its scaled Jacobian in parametric space: the minimum,
    /// over its 8 corners and its center, of det(J) / (|J0| |J1| |J2|), where
    /// J = d(u, v, w) / d(xi, eta, zeta) and Ji its columns. In [-1, 1]: 1 for
    /// a box, <= 0 when inverted.
    const std::vector<double>& scaledJacobians() const { return scaledJacobians_; }

    /// Per hexahedron, its distortion at each of its 8 Gauss points
    /// (2 x 2 x 2, VTK_HEXAHEDRON corner order): det(d(u, v, w) / dx), the
    /// local ratio of parametric to world volume.
    const std::vector<std::array<double, 8>>& distortions() const { return distortions_; }
    /// Largest distortion of the region, over all hexahedra and Gauss points.
    double maxDistortion() const { return maxDistortion_; }
    /// distortions() divided by maxDistortion(): at most 1, <= 0 where the map
    /// is inverted. All 0 if maxDistortion() <= 0.
    std::vector<std::array<double, 8>> normalizedDistortions() const;

    /// Per hexahedron, the cut heuristic (lower is better):
    ///
    ///   (1 + minNormalizedDistortion + scaledJacobian) / (2 * scaling)
    ///
    /// with minNormalizedDistortion the smallest of its 8
    /// normalizedDistortions(), and scaling the minimum over its 8 nodes of
    ///
    ///   2^(1/n) * (u v w (1-u)(1-v)(1-w))^(1 / (6n))
    ///
    /// for the node's (u, v, w) and n = heuristicPower(). The scaling is 1 at
    /// the cube's center and 0 on its sides; a larger n flattens it. Where the
    /// scaling is 0 (a hexahedron touching a side), the heuristic is +infinity.
    std::vector<double> cutHeuristic() const;
    /// Index of the hexahedron with the smallest cutHeuristic() (the first
    /// one on ties), or -1 if there are none.
    int bestCutHex() const;

    /// Exponent n of cutHeuristic()'s scaling. Default 10.
    double heuristicPower() const { return heuristicPower_; }
    /// Throws std::invalid_argument if n <= 0.
    void setHeuristicPower(double n);

    /// Stiffness matrix of the Laplacian on a Q1 hexahedron with corners X
    /// (VTK_HEXAHEDRON order), integrated with 2 x 2 x 2 Gauss points.
    /// Throws CubifierError for a degenerate hexahedron.
    static Eigen::Matrix<double, 8, 8> hexStiffness(const std::array<Vec3, 8>& X);

    /// Solves K x = 0 on the graph of the symmetric matrix K: values of the
    /// `fixed` nodes are kept, every other node connected to a fixed one is
    /// solved and becomes fixed. Returns how many nodes stay free (in
    /// components with no fixed node). Throws CubifierError if the solve
    /// fails.
    static std::size_t solveHarmonic(const Eigen::SparseMatrix<double>& K, std::vector<bool>& fixed,
                                     std::vector<double>& values);

private:
    void build();

    const VoxelMeshCutter& cutter_;
    std::size_t primary_;

    std::vector<Index> corners_;
    std::vector<Hex> hexes_;
    std::vector<VoxelId> hexVoxels_;
    std::vector<Vec3> uvw_;
    std::vector<NodeKind> kinds_;
    std::vector<double> jacobians_;
    std::vector<double> scaledJacobians_;
    std::vector<std::array<double, 8>> distortions_;
    double maxDistortion_ = 0.0;
    int conflicts_ = 0;
    double heuristicPower_ = 10.0;
};
