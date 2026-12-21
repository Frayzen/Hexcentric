#pragma once

#include "GridCellMesh.hpp"
#include "VoxelMeshCutter.hpp"

#include <Eigen/Core>
#include <Eigen/Sparse>

#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

struct CubifierError : std::runtime_error
{
    using std::runtime_error::runtime_error;
};

/// Maps a primary region onto the unit cube [0, 1]^3, its parametric space:
/// each node (grid corner) of the region's hexahedra gets (u, v, w).
///
/// Constraints are applied in order (doc/algorithm.typ, "Parametrization"):
/// box corners, edge paths, box sides, then harmonic solves on the skin and
/// in the volume. A constraint on a coordinate already fixed is ignored, and
/// counted in conflicts() if it disagrees.
///
/// The cutter must outlive the Cubifier and keep its primary regions.
class Cubifier
{
public:
    using Index = VoxelMesh::Index;
    using Vec3 = Eigen::Vector3d;
    using Hex = HexMesh::Cell;

    /// What fixed a node's coordinates.
    enum NodeKind : std::uint8_t
    {
        Interior = 0,
        Surface = 1,
        EdgeNode = 2,
        Corner = 3,
    };

    /// Throws std::out_of_range for a bad index, and CubifierError if a
    /// constraint is not on the region or a solve fails.
    Cubifier(const VoxelMeshCutter& cutter, std::size_t primary);

    const VoxelMeshCutter& cutter() const { return cutter_; }
    std::size_t primaryIndex() const { return primary_; }

    // --- The region's hexahedral mesh ---------------------------------------

    std::size_t nodeCount() const { return hexMesh_.pointCount(); }
    /// Grid corner (VoxelMesh::cornerIndex) of each node.
    const std::vector<Index>& nodeCorners() const { return hexMesh_.pointCorners(); }
    const Vec3& nodePosition(int node) const { return hexMesh_.point(node); }
    /// One hexahedron per voxel of the region, in the region's voxel order.
    const std::vector<Hex>& hexes() const { return hexMesh_.cells(); }
    const std::vector<VoxelId>& hexVoxels() const { return hexMesh_.groups(); }

    // --- The parametrization ------------------------------------------------

    /// (u, v, w) of each node.
    const std::vector<Vec3>& parametric() const { return uvw_; }
    const std::vector<NodeKind>& nodeKinds() const { return kinds_; }
    int conflicts() const { return conflicts_; }

    // --- Quality, per hexahedron --------------------------------------------

    /// det(d(u, v, w) / dx) at the center, times the voxel volume. <= 0 when
    /// the hexahedron is inverted.
    const std::vector<double>& jacobians() const { return jacobians_; }
    int invertedCount() const;
    /// d(u, v, w) / dx at the center: column a is how fast the parametric
    /// position moves per unit of world distance along axis a.
    Eigen::Matrix3d mapJacobian(int hex) const;

    /// Minimum over the 8 corners and the center of det(J) / (|J0| |J1| |J2|),
    /// J = d(u, v, w) / d(xi, eta, zeta). In [-1, 1], 1 for a box.
    const std::vector<double>& scaledJacobians() const { return scaledJacobians_; }

    /// min over the 8 Gauss points of det(J), J = d(u, v, w) / d(xi, eta, zeta),
    /// times V_ref / V_elem: the volume of the reference hexahedron [-1, 1]^3,
    /// 8, over that of the hexahedron in parametric space (the integral of
    /// det(J)). 1 for a parallelepiped, lower where the map is uneven.
    const std::vector<double>& hexDistortions() const { return hexDistortions_; }

    /// V_hex: volume of the hexahedron in parametric space, the integral of
    /// det(J) over [-1, 1]^3. They sum to 1 over a primary region.
    const std::vector<double>& parametricVolumes() const { return parametricVolumes_; }

    /// det(d(u, v, w) / dx) at the 8 Gauss points (VTK_HEXAHEDRON order).
    const std::vector<std::array<double, 8>>& distortions() const { return distortions_; }
    double maxDistortion() const { return maxDistortion_; }
    /// distortions() / maxDistortion(), or all 0 if maxDistortion() <= 0.
    std::vector<std::array<double, 8>> normalizedDistortions() const;

    /// (1 + min normalized distortion + scaled Jacobian) / (2 * scaling), the
    /// scaling being the minimum over the hexahedron's nodes of
    /// 2^(1/n) * (u v w (1-u)(1-v)(1-w))^(1 / (6n)), n = heuristicPower().
    /// +infinity where the scaling is 0. Lower is a better place to cut.
    std::vector<double> cutHeuristic() const;
    /// Index of the smallest cutHeuristic() (first on ties), or -1.
    int bestCutHex() const;

    double heuristicPower() const { return heuristicPower_; }
    /// Throws std::invalid_argument if n <= 0.
    void setHeuristicPower(double n);

    // --- Building blocks ----------------------------------------------------

    /// Laplacian stiffness of a Q1 hexahedron with corners X (VTK order),
    /// 2 x 2 x 2 Gauss points. Throws CubifierError if it is degenerate.
    static Eigen::Matrix<double, 8, 8> hexStiffness(const std::array<Vec3, 8>& X);

    /// Solves K x = 0 keeping the `fixed` values: every node connected to a
    /// fixed one is solved and becomes fixed. Returns how many nodes stay
    /// free. Throws CubifierError if the solve fails.
    static std::size_t solveHarmonic(const Eigen::SparseMatrix<double>& K, std::vector<bool>& fixed,
                                     std::vector<double>& values);

private:
    using ShapeGradients = Eigen::Matrix<double, 8, 3>;
    class Constraints;

    const VoxelMeshCutter::PrimaryRegion& region() const { return cutter_.primaryRegions()[primary_]; }
    std::string description() const;
    int nodeAtCorner(Index cornerIndex, const char* what) const;
    std::vector<int> skinNodes() const;

    void constrainCorners(Constraints& constraints);
    void constrainEdges(Constraints& constraints);
    void constrainSides(Constraints& constraints, const std::vector<int>& skinNode);
    void solveOnSkin(Constraints& constraints, const std::vector<int>& skinNode) const;
    void solveInVolume(Constraints& constraints) const;
    void computeQuality();

    Eigen::Matrix3d worldJacobian(const Hex& hex, const ShapeGradients& gradients) const;
    Eigen::Matrix3d parametricJacobian(const Hex& hex, const ShapeGradients& gradients) const;
    double scaledJacobian(const Hex& hex) const;
    std::array<double, 8> gaussDistortions(const Hex& hex) const;
    double parametricVolume(const Hex& hex) const;
    double hexDistortion(const Hex& hex) const;

    const VoxelMeshCutter& cutter_;
    std::size_t primary_;
    GridHexMesh hexMesh_;

    std::vector<Vec3> uvw_;
    std::vector<NodeKind> kinds_;
    int conflicts_ = 0;
    std::vector<double> jacobians_;
    std::vector<double> scaledJacobians_;
    std::vector<double> hexDistortions_;
    std::vector<double> parametricVolumes_;
    std::vector<std::array<double, 8>> distortions_;
    double maxDistortion_ = 0.0;
    double heuristicPower_ = 10.0;
};
