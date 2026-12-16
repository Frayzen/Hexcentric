#include "Cubifier.hpp"

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <string>

namespace
{

using Vec3 = Eigen::Vector3d;
using ShapeGradients = Eigen::Matrix<double, 8, 3>;

const VoxelMeshCutter::PrimaryRegion& checkedRegion(const VoxelMeshCutter& cutter, std::size_t primary)
{
    if (primary >= cutter.primaryRegions().size())
        throw std::out_of_range("Cubifier: no primary region " + std::to_string(primary));
    return cutter.primaryRegions()[primary];
}

Vec3 cubeCorner(int c) { return VoxelMesh::cubeCornerOffset(c).cast<double>().matrix(); }

/// Corner i of the reference hexahedron [-1, 1]^3, VTK_HEXAHEDRON order.
Vec3 referenceCorner(int i)
{
    return 2.0 * VoxelMesh::hexCornerOffset(i).cast<double>().matrix() - Vec3::Ones();
}

/// Gradients of the 8 Q1 shape functions at a point of [-1, 1]^3, one row per corner.
ShapeGradients shapeGradients(const Vec3& at)
{
    ShapeGradients gradients;
    for (int i = 0; i < 8; ++i)
    {
        const Vec3 s = referenceCorner(i);
        gradients(i, 0) = s[0] * (1.0 + s[1] * at[1]) * (1.0 + s[2] * at[2]) / 8.0;
        gradients(i, 1) = s[1] * (1.0 + s[0] * at[0]) * (1.0 + s[2] * at[2]) / 8.0;
        gradients(i, 2) = s[2] * (1.0 + s[0] * at[0]) * (1.0 + s[1] * at[1]) / 8.0;
    }
    return gradients;
}

const double gaussPoint = 1.0 / std::sqrt(3.0);

const ShapeGradients& centerGradients()
{
    static const ShapeGradients gradients = shapeGradients(Vec3::Zero());
    return gradients;
}

/// At the 8 corners, then the center.
const std::array<ShapeGradients, 9>& cornerAndCenterGradients()
{
    static const std::array<ShapeGradients, 9> gradients = [] {
        std::array<ShapeGradients, 9> atPoints;
        for (int i = 0; i < 8; ++i)
            atPoints[i] = shapeGradients(referenceCorner(i));
        atPoints[8] = centerGradients();
        return atPoints;
    }();
    return gradients;
}

/// At the 8 Gauss points, VTK_HEXAHEDRON order.
const std::array<ShapeGradients, 8>& gaussPointGradients()
{
    static const std::array<ShapeGradients, 8> gradients = [] {
        std::array<ShapeGradients, 8> atPoints;
        for (int i = 0; i < 8; ++i)
            atPoints[i] = shapeGradients(gaussPoint * referenceCorner(i));
        return atPoints;
    }();
    return gradients;
}

template <int N>
Eigen::SparseMatrix<double> assembleStiffness(const std::vector<std::array<std::int32_t, N>>& cells,
                                              const Eigen::Matrix<double, N, N>& element,
                                              std::size_t nodeCount)
{
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(cells.size() * N * N);
    for (const auto& cell : cells)
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                triplets.emplace_back(cell[i], cell[j], element(i, j));
    const auto n = static_cast<Eigen::Index>(nodeCount);
    Eigen::SparseMatrix<double> K(n, n);
    K.setFromTriplets(triplets.begin(), triplets.end());
    K.makeCompressed();
    return K;
}

/// Q1 stiffness of a square, whatever its size.
Eigen::Matrix4d squareStiffness()
{
    Eigen::Matrix4d K;
    K << 4, -1, -2, -1, -1, 4, -1, -2, -2, -1, 4, -1, -1, -2, -1, 4;
    return K / 6.0;
}

/// 1 at the cube's center, 0 on its sides.
double centerScaling(const Vec3& uvw, double power)
{
    const Vec3 inCube = uvw.cwiseMax(0.0).cwiseMin(1.0); // solver noise may leave the cube
    return std::pow(2.0, 1.0 / power) *
           std::pow((Vec3::Ones() - inCube).prod() * inCube.prod(), 1.0 / (6.0 * power));
}

std::vector<bool> reachableFrom(const Eigen::SparseMatrix<double>& K, const std::vector<bool>& start)
{
    std::vector<bool> reached = start;
    std::queue<std::size_t> pending;
    for (std::size_t i = 0; i < start.size(); ++i)
        if (start[i])
            pending.push(i);
    while (!pending.empty())
    {
        const std::size_t i = pending.front();
        pending.pop();
        for (Eigen::SparseMatrix<double>::InnerIterator it(K, static_cast<Eigen::Index>(i)); it; ++it)
        {
            const auto j = static_cast<std::size_t>(it.row());
            if (!reached[j])
            {
                reached[j] = true;
                pending.push(j);
            }
        }
    }
    return reached;
}

Eigen::VectorXd solveConjugateGradient(const Eigen::SparseMatrix<double>& A, const Eigen::VectorXd& rhs)
{
    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>, Eigen::Lower | Eigen::Upper,
                             Eigen::IncompleteCholesky<double>>
        solver;
    solver.setMaxIterations(10000);
    solver.setTolerance(1e-10);
    solver.compute(A);
    if (solver.info() != Eigen::Success)
        throw CubifierError("conjugate gradient: factorization failed");
    const Eigen::VectorXd x = solver.solve(rhs);
    if (solver.info() != Eigen::Success || !x.allFinite())
        throw CubifierError("conjugate gradient: no convergence (error " + std::to_string(solver.error()) +
                            " after " + std::to_string(solver.iterations()) + " iterations)");
    return x;
}

} // namespace

/// Parametric coordinates fixed so far, per axis.
class Cubifier::Constraints
{
public:
    explicit Constraints(std::size_t nodeCount)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            fixed[axis].assign(nodeCount, false);
            value[axis].assign(nodeCount, 0.0);
        }
    }

    void fix(int node, int axis, double x)
    {
        if (fixed[axis][node])
        {
            if (std::abs(value[axis][node] - x) > 1e-9)
                ++conflicts;
            return;
        }
        fixed[axis][node] = true;
        value[axis][node] = x;
    }

    void fix(int node, const Vec3& uvw)
    {
        for (int axis = 0; axis < 3; ++axis)
            fix(node, axis, uvw[axis]);
    }

    Vec3 uvw(std::size_t node) const { return {value[0][node], value[1][node], value[2][node]}; }

    std::array<std::vector<bool>, 3> fixed;
    std::array<std::vector<double>, 3> value;
    int conflicts = 0;
};

// =============================================================================
// Building blocks
// =============================================================================

Eigen::Matrix<double, 8, 8> Cubifier::hexStiffness(const std::array<Vec3, 8>& X)
{
    Eigen::Matrix<double, 8, 8> stiffness = Eigen::Matrix<double, 8, 8>::Zero();
    for (const double xi : {-gaussPoint, gaussPoint})
        for (const double eta : {-gaussPoint, gaussPoint})
            for (const double zeta : {-gaussPoint, gaussPoint})
            {
                const ShapeGradients dN = shapeGradients(Vec3(xi, eta, zeta));
                Eigen::Matrix3d J = Eigen::Matrix3d::Zero(); // dx / d(xi, eta, zeta)
                for (int i = 0; i < 8; ++i)
                    J.noalias() += X[i] * dN.row(i);
                const double detJ = J.determinant();
                if (!std::isfinite(detJ) || detJ <= 1e-300)
                    throw CubifierError("degenerate hexahedron");
                const ShapeGradients gradN = J.transpose().fullPivLu().solve(dN.transpose()).transpose();
                stiffness.noalias() += gradN * gradN.transpose() * detJ;
            }
    return stiffness;
}

std::size_t Cubifier::solveHarmonic(const Eigen::SparseMatrix<double>& K, std::vector<bool>& fixed,
                                    std::vector<double>& values)
{
    const std::size_t n = static_cast<std::size_t>(K.rows());
    const std::vector<bool> connected = reachableFrom(K, fixed);

    std::vector<std::size_t> unknowns;
    std::vector<Eigen::Index> unknownOf(n, -1);
    std::size_t isolated = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
        if (fixed[i])
            continue;
        if (!connected[i])
        {
            ++isolated;
            continue;
        }
        unknownOf[i] = static_cast<Eigen::Index>(unknowns.size());
        unknowns.push_back(i);
    }
    if (unknowns.empty())
        return isolated;

    // K_II x_I = -K_IB x_B
    const auto m = static_cast<Eigen::Index>(unknowns.size());
    std::vector<Eigen::Triplet<double>> triplets;
    Eigen::VectorXd rhs = Eigen::VectorXd::Zero(m);
    for (Eigen::Index row = 0; row < m; ++row)
        for (Eigen::SparseMatrix<double>::InnerIterator it(K, static_cast<Eigen::Index>(unknowns[row])); it;
             ++it)
        {
            const auto j = static_cast<std::size_t>(it.row());
            if (fixed[j])
                rhs[row] -= it.value() * values[j];
            else if (unknownOf[j] >= 0)
                triplets.emplace_back(row, unknownOf[j], it.value());
        }
    Eigen::SparseMatrix<double> A(m, m);
    A.setFromTriplets(triplets.begin(), triplets.end());
    A.makeCompressed();

    const Eigen::VectorXd x = solveConjugateGradient(A, rhs);
    for (Eigen::Index row = 0; row < m; ++row)
    {
        values[unknowns[row]] = x[row];
        fixed[unknowns[row]] = true;
    }
    return isolated;
}

// =============================================================================
// Parametrization
// =============================================================================

Cubifier::Cubifier(const VoxelMeshCutter& cutter, std::size_t primary)
    : cutter_(cutter),
      primary_(primary),
      hexMesh_(voxelHexahedra(cutter.mesh(), checkedRegion(cutter, primary).region->voxels()))
{
    if (nodeCount() == 0)
        throw CubifierError(description() + " has no voxels");

    kinds_.assign(nodeCount(), Interior);
    Constraints constraints(nodeCount());
    constrainCorners(constraints);
    constrainEdges(constraints);
    const std::vector<int> skinNode = skinNodes();
    constrainSides(constraints, skinNode);
    solveOnSkin(constraints, skinNode);
    solveInVolume(constraints);
    conflicts_ = constraints.conflicts;

    for (std::size_t node = 0; node < nodeCount(); ++node)
        uvw_.push_back(constraints.uvw(node));
    computeQuality();
}

std::string Cubifier::description() const { return "primary region " + std::to_string(primary_); }

int Cubifier::nodeAtCorner(Index cornerIndex, const char* what) const
{
    const int node = hexMesh_.findCornerPoint(cornerIndex);
    if (node == GridHexMesh::noPoint)
        throw CubifierError(description() + ": " + what + " is not on the region");
    return node;
}

std::vector<int> Cubifier::skinNodes() const
{
    std::vector<int> skinNode;
    for (const Index corner : region().region->boundaries().pointCorners())
        skinNode.push_back(nodeAtCorner(corner, "a skin point"));
    return skinNode;
}

void Cubifier::constrainCorners(Constraints& constraints)
{
    const VoxelMesh& mesh = cutter_.mesh();
    for (int corner = 0; corner < 8; ++corner)
    {
        const Index cornerIndex = mesh.cornerIndex(cutter_.node(*region().duals[corner]));
        const int node = nodeAtCorner(cornerIndex, "a corner node");
        kinds_[node] = Corner;
        constraints.fix(node, cubeCorner(corner));
    }
}

void Cubifier::constrainEdges(Constraints& constraints)
{
    for (int k = 0; k < 12; ++k)
    {
        const auto& path = cutter_.primaryEdges()[region().edges[k]].path;
        const int axis = VoxelMeshCutter::boxEdgeAxis(k);
        const double steps = static_cast<double>(path.size() - 1);
        for (std::size_t step = 0; step < path.size(); ++step)
        {
            const int node = nodeAtCorner(path[step], "an edge path");
            if (kinds_[node] != Corner)
                kinds_[node] = EdgeNode;
            Vec3 uvw = cubeCorner(VoxelMeshCutter::boxEdgeCorner(k));
            uvw[axis] = static_cast<double>(step) / steps;
            constraints.fix(node, uvw);
        }
    }
}

void Cubifier::constrainSides(Constraints& constraints, const std::vector<int>& skinNode)
{
    for (const int node : skinNode)
        if (kinds_[node] == Interior)
            kinds_[node] = Surface;

    const MeshRegionBoundaries& skin = region().region->boundaries();
    for (std::size_t q = 0; q < skin.cellCount(); ++q)
    {
        const int side = region().skinFaces[q];
        for (const QuadMesh::PointId p : skin.cells()[q])
            constraints.fix(skinNode[p], side / 2, side % 2);
    }
}

void Cubifier::solveOnSkin(Constraints& constraints, const std::vector<int>& skinNode) const
{
    const MeshRegionBoundaries& skin = region().region->boundaries();
    const std::size_t pointCount = skin.pointCount();
    const Eigen::SparseMatrix<double> K = assembleStiffness<4>(skin.cells(), squareStiffness(), pointCount);

    for (int axis = 0; axis < 3; ++axis)
    {
        std::vector<bool> fixed(pointCount);
        std::vector<double> values(pointCount);
        for (std::size_t p = 0; p < pointCount; ++p)
        {
            fixed[p] = constraints.fixed[axis][skinNode[p]];
            values[p] = constraints.value[axis][skinNode[p]];
        }
        solveHarmonic(K, fixed, values);
        for (std::size_t p = 0; p < pointCount; ++p)
            if (fixed[p])
                constraints.fix(skinNode[p], axis, values[p]);
    }
}

void Cubifier::solveInVolume(Constraints& constraints) const
{
    // Voxels are all the same box: one element matrix for all.
    std::array<Vec3, 8> voxelCorners;
    for (int i = 0; i < 8; ++i)
        voxelCorners[i] =
            VoxelMesh::hexCornerOffset(i).cast<double>().matrix().cwiseProduct(cutter_.mesh().voxelSize());
    const Eigen::SparseMatrix<double> K = assembleStiffness<8>(hexes(), hexStiffness(voxelCorners), nodeCount());

    for (int axis = 0; axis < 3; ++axis)
    {
        const std::size_t free = solveHarmonic(K, constraints.fixed[axis], constraints.value[axis]);
        if (free > 0)
            throw CubifierError(description() + ": " + std::to_string(free) +
                                " node(s) not connected to any constraint");
    }
}

// =============================================================================
// Quality
// =============================================================================

Eigen::Matrix3d Cubifier::worldJacobian(const Hex& hex, const ShapeGradients& gradients) const
{
    Eigen::Matrix3d J = Eigen::Matrix3d::Zero();
    for (int i = 0; i < 8; ++i)
        J.noalias() += nodePosition(hex[i]) * gradients.row(i);
    return J;
}

Eigen::Matrix3d Cubifier::parametricJacobian(const Hex& hex, const ShapeGradients& gradients) const
{
    Eigen::Matrix3d J = Eigen::Matrix3d::Zero();
    for (int i = 0; i < 8; ++i)
        J.noalias() += uvw_[hex[i]] * gradients.row(i);
    return J;
}

double Cubifier::scaledJacobian(const Hex& hex) const
{
    const double collapsed = -1.0;
    double scaled = 1.0;
    for (const ShapeGradients& gradients : cornerAndCenterGradients())
    {
        const Eigen::Matrix3d J = parametricJacobian(hex, gradients);
        const double columnLengths = J.col(0).norm() * J.col(1).norm() * J.col(2).norm();
        scaled = std::min(scaled, columnLengths > 0.0 ? J.determinant() / columnLengths : collapsed);
    }
    return scaled;
}

std::array<double, 8> Cubifier::gaussDistortions(const Hex& hex) const
{
    std::array<double, 8> distortion{};
    for (int i = 0; i < 8; ++i)
    {
        const ShapeGradients& gradients = gaussPointGradients()[i];
        distortion[i] =
            parametricJacobian(hex, gradients).determinant() / worldJacobian(hex, gradients).determinant();
    }
    return distortion;
}

void Cubifier::computeQuality()
{
    const double voxelVolume = cutter_.mesh().voxelSize().prod();
    maxDistortion_ = -std::numeric_limits<double>::infinity();
    for (const Hex& hex : hexes())
    {
        jacobians_.push_back(parametricJacobian(hex, centerGradients()).determinant() /
                             worldJacobian(hex, centerGradients()).determinant() * voxelVolume);
        scaledJacobians_.push_back(scaledJacobian(hex));
        distortions_.push_back(gaussDistortions(hex));
        for (const double d : distortions_.back())
            maxDistortion_ = std::max(maxDistortion_, d);
    }
}

Eigen::Matrix3d Cubifier::mapJacobian(int hex) const
{
    const Hex& cell = hexes().at(static_cast<std::size_t>(hex));
    return parametricJacobian(cell, centerGradients()) * worldJacobian(cell, centerGradients()).inverse();
}

int Cubifier::invertedCount() const
{
    return static_cast<int>(
        std::count_if(jacobians_.begin(), jacobians_.end(), [](double j) { return j <= 0.0; }));
}

std::vector<std::array<double, 8>> Cubifier::normalizedDistortions() const
{
    std::vector<std::array<double, 8>> normalized(distortions_.size());
    for (std::size_t h = 0; h < normalized.size(); ++h)
        for (int i = 0; i < 8; ++i)
            normalized[h][i] = maxDistortion_ > 0.0 ? distortions_[h][i] / maxDistortion_ : 0.0;
    return normalized;
}

void Cubifier::setHeuristicPower(double n)
{
    if (!(n > 0.0))
        throw std::invalid_argument("Cubifier::setHeuristicPower: n must be > 0");
    heuristicPower_ = n;
}

std::vector<double> Cubifier::cutHeuristic() const
{
    std::vector<double> nodeScaling;
    for (const Vec3& uvw : uvw_)
        nodeScaling.push_back(centerScaling(uvw, heuristicPower_));

    const auto normalized = normalizedDistortions();
    std::vector<double> heuristic(hexes().size());
    for (std::size_t h = 0; h < hexes().size(); ++h)
    {
        double scaling = std::numeric_limits<double>::infinity();
        for (const int node : hexes()[h])
            scaling = std::min(scaling, nodeScaling[node]);
        const double minDistortion = *std::min_element(normalized[h].begin(), normalized[h].end());
        heuristic[h] = scaling > 0.0 ? (1.0 + minDistortion + scaledJacobians_[h]) / (2.0 * scaling)
                                     : std::numeric_limits<double>::infinity();
    }
    return heuristic;
}

int Cubifier::bestCutHex() const
{
    const auto heuristic = cutHeuristic();
    if (heuristic.empty())
        return -1;
    return static_cast<int>(std::min_element(heuristic.begin(), heuristic.end()) - heuristic.begin());
}
