#include "Cubifier.hpp"

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <string>
#include <unordered_map>

namespace
{

using Index3 = VoxelMesh::Index3;

/// VTK_HEXAHEDRON corner offsets, also the sign pattern of the shape functions.
constexpr int kHexCorners[8][3] = {
    {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
    {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1},
};

/// Gradients of the 8 Q1 shape functions at reference point (xi, eta, zeta)
/// in [-1, 1]^3, one row per corner.
Eigen::Matrix<double, 8, 3> shapeGradients(double xi, double eta, double zeta)
{
    Eigen::Matrix<double, 8, 3> dN;
    for (int i = 0; i < 8; ++i)
    {
        const double sx = 2.0 * kHexCorners[i][0] - 1.0;
        const double sy = 2.0 * kHexCorners[i][1] - 1.0;
        const double sz = 2.0 * kHexCorners[i][2] - 1.0;
        dN(i, 0) = sx * (1.0 + sy * eta) * (1.0 + sz * zeta) / 8.0;
        dN(i, 1) = sy * (1.0 + sx * xi) * (1.0 + sz * zeta) / 8.0;
        dN(i, 2) = sz * (1.0 + sx * xi) * (1.0 + sy * eta) / 8.0;
    }
    return dN;
}

} // namespace

// =============================================================================
// Building blocks
// =============================================================================

Eigen::Matrix<double, 8, 8> Cubifier::hexStiffness(const std::array<Vec3, 8>& X)
{
    const double g = 1.0 / std::sqrt(3.0);
    Eigen::Matrix<double, 8, 8> Ke = Eigen::Matrix<double, 8, 8>::Zero();
    for (const double xi : {-g, g})
        for (const double eta : {-g, g})
            for (const double zeta : {-g, g})
            {
                const Eigen::Matrix<double, 8, 3> dN = shapeGradients(xi, eta, zeta);
                Eigen::Matrix3d J = Eigen::Matrix3d::Zero(); // dx / d(xi, eta, zeta)
                for (int i = 0; i < 8; ++i)
                    J.noalias() += X[static_cast<std::size_t>(i)] * dN.row(i);
                const double detJ = J.determinant();
                if (!std::isfinite(detJ) || detJ <= 1e-300)
                    throw CubifierError("degenerate hexahedron");
                // gradN = dN J^-1, solved rather than inverted.
                const Eigen::Matrix<double, 8, 3> gradN =
                    J.transpose().fullPivLu().solve(dN.transpose()).transpose();
                Ke.noalias() += gradN * gradN.transpose() * detJ;
            }
    return Ke;
}

std::size_t Cubifier::solveHarmonic(const Eigen::SparseMatrix<double>& K, std::vector<bool>& fixed,
                                    std::vector<double>& values)
{
    const std::size_t n = static_cast<std::size_t>(K.rows());

    // Nodes connected to a fixed node (K is symmetric: column i lists its
    // neighbours).
    std::vector<bool> connected(n, false);
    std::queue<std::size_t> pending;
    for (std::size_t i = 0; i < n; ++i)
        if (fixed[i])
        {
            connected[i] = true;
            pending.push(i);
        }
    while (!pending.empty())
    {
        const std::size_t i = pending.front();
        pending.pop();
        for (Eigen::SparseMatrix<double>::InnerIterator it(K, static_cast<Eigen::Index>(i)); it; ++it)
        {
            const std::size_t j = static_cast<std::size_t>(it.row());
            if (!connected[j])
            {
                connected[j] = true;
                pending.push(j);
            }
        }
    }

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
    const Eigen::Index m = static_cast<Eigen::Index>(unknowns.size());
    std::vector<Eigen::Triplet<double>> triplets;
    Eigen::VectorXd rhs = Eigen::VectorXd::Zero(m);
    for (Eigen::Index r = 0; r < m; ++r)
        for (Eigen::SparseMatrix<double>::InnerIterator it(
                 K, static_cast<Eigen::Index>(unknowns[static_cast<std::size_t>(r)]));
             it; ++it)
        {
            const std::size_t j = static_cast<std::size_t>(it.row());
            if (fixed[j])
                rhs[r] -= it.value() * values[j];
            else if (unknownOf[j] >= 0)
                triplets.emplace_back(r, unknownOf[j], it.value());
        }
    Eigen::SparseMatrix<double> A(m, m);
    A.setFromTriplets(triplets.begin(), triplets.end());
    A.makeCompressed();

    constexpr int maxIterations = 10000;
    constexpr double tolerance = 1e-10;
    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>, Eigen::Lower | Eigen::Upper,
                             Eigen::IncompleteCholesky<double>>
        solver;
    solver.setMaxIterations(maxIterations);
    solver.setTolerance(tolerance);
    solver.compute(A);
    if (solver.info() != Eigen::Success)
        throw CubifierError("conjugate gradient: factorization failed");
    const Eigen::VectorXd x = solver.solve(rhs);
    if (solver.info() != Eigen::Success || !x.allFinite())
        throw CubifierError("conjugate gradient: no convergence (error " +
                            std::to_string(solver.error()) + " after " +
                            std::to_string(solver.iterations()) + " iterations)");

    for (Eigen::Index r = 0; r < m; ++r)
    {
        const std::size_t i = unknowns[static_cast<std::size_t>(r)];
        values[i] = x[r];
        fixed[i] = true;
    }
    return isolated;
}

// =============================================================================
// Cubifier
// =============================================================================

Cubifier::Cubifier(const VoxelMeshCutter& cutter, std::size_t primary)
    : cutter_(cutter), primary_(primary)
{
    if (primary >= cutter.primaryRegions().size())
        throw std::out_of_range("Cubifier: no primary region " + std::to_string(primary));
    build();
}

Cubifier::Vec3 Cubifier::nodePosition(int node) const
{
    const VoxelMesh& mesh = cutter_.mesh();
    return mesh.cornerPosition(mesh.cornerFromIndex(corners_[static_cast<std::size_t>(node)]));
}

std::vector<std::array<double, 8>> Cubifier::normalizedDistortions() const
{
    std::vector<std::array<double, 8>> out(distortions_.size());
    if (maxDistortion_ <= 0.0)
    {
        for (auto& d : out)
            d.fill(0.0);
        return out;
    }
    for (std::size_t h = 0; h < out.size(); ++h)
        for (std::size_t g = 0; g < 8; ++g)
            out[h][g] = distortions_[h][g] / maxDistortion_;
    return out;
}

void Cubifier::setHeuristicPower(double n)
{
    if (!(n > 0.0))
        throw std::invalid_argument("Cubifier::setHeuristicPower: n must be > 0");
    heuristicPower_ = n;
}

std::vector<double> Cubifier::cutHeuristic() const
{
    const double n = heuristicPower_;
    const auto normalized = normalizedDistortions();

    // Per node: 2^(1/n) * (u v w (1-u)(1-v)(1-w))^(1 / (6n)).
    std::vector<double> nodeScaling(uvw_.size());
    for (std::size_t i = 0; i < uvw_.size(); ++i)
    {
        // Solver noise may put a node a hair outside the cube.
        const Vec3 p = uvw_[i].cwiseMax(0.0).cwiseMin(1.0);
        nodeScaling[i] = std::pow(2.0, 1.0 / n) *
                         std::pow((Vec3::Ones() - p).prod() * p.prod(), 1.0 / (6.0 * n));
    }

    std::vector<double> out(hexes_.size());
    for (std::size_t h = 0; h < hexes_.size(); ++h)
    {
        double scaling = std::numeric_limits<double>::infinity();
        for (const int id : hexes_[h])
            scaling = std::min(scaling, nodeScaling[static_cast<std::size_t>(id)]);
        const double minDistortion = *std::min_element(normalized[h].begin(), normalized[h].end());
        out[h] = scaling > 0.0 ? (1.0 + minDistortion + scaledJacobians_[h]) / (2.0 * scaling)
                               : std::numeric_limits<double>::infinity();
    }
    return out;
}

int Cubifier::bestCutHex() const
{
    const auto h = cutHeuristic();
    if (h.empty())
        return -1;
    return static_cast<int>(std::min_element(h.begin(), h.end()) - h.begin());
}

int Cubifier::invertedCount() const
{
    int n = 0;
    for (const double j : jacobians_)
        n += j <= 0.0;
    return n;
}

void Cubifier::build()
{
    const VoxelMesh& mesh = cutter_.mesh();
    const VoxelMeshCutter::PrimaryRegion& region = cutter_.primaryRegions()[primary_];
    const std::string where = "primary region " + std::to_string(primary_);

    // --- Hexahedral mesh of the region ----------------------------------------
    std::unordered_map<Index, int> nodeOf; // grid corner -> local node
    auto node = [&](Index corner) {
        const auto [it, inserted] = nodeOf.try_emplace(corner, static_cast<int>(corners_.size()));
        if (inserted)
            corners_.push_back(corner);
        return it->second;
    };
    for (const VoxelId v : region.region->voxels())
    {
        Hex hex;
        for (int i = 0; i < 8; ++i)
            hex[static_cast<std::size_t>(i)] = node(mesh.cornerIndex(
                mesh.position(v) + Index3(kHexCorners[i][0], kHexCorners[i][1], kHexCorners[i][2])));
        hexes_.push_back(hex);
        hexVoxels_.push_back(v);
    }
    const std::size_t n = corners_.size();
    if (n == 0)
        throw CubifierError(where + " has no voxels");
    auto localNode = [&](Index corner, const char* what) {
        const auto it = nodeOf.find(corner);
        if (it == nodeOf.end())
            throw CubifierError(where + ": " + what + " is not on the region");
        return it->second;
    };

    // Parametric constraints, per coordinate.
    std::array<std::vector<bool>, 3> fixed;
    std::array<std::vector<double>, 3> value;
    for (int a = 0; a < 3; ++a)
    {
        fixed[static_cast<std::size_t>(a)].assign(n, false);
        value[static_cast<std::size_t>(a)].assign(n, 0.0);
    }
    kinds_.assign(n, Interior);
    auto constrain = [&](int i, int a, double x) {
        auto& f = fixed[static_cast<std::size_t>(a)];
        auto& val = value[static_cast<std::size_t>(a)];
        const std::size_t ui = static_cast<std::size_t>(i);
        if (f[ui])
        {
            if (std::abs(val[ui] - x) > 1e-9)
                ++conflicts_;
            return;
        }
        f[ui] = true;
        val[ui] = x;
    };
    auto cubeCorner = [](int c) { return Vec3(c & 1, (c >> 1) & 1, (c >> 2) & 1); };

    // --- 1. Corners -------------------------------------------------------------
    for (int c = 0; c < 8; ++c)
    {
        const int i = localNode(mesh.cornerIndex(cutter_.node(*region.duals[static_cast<std::size_t>(c)])),
                                "a corner node");
        kinds_[static_cast<std::size_t>(i)] = Corner;
        for (int a = 0; a < 3; ++a)
            constrain(i, a, cubeCorner(c)[a]);
    }

    // --- 2. Edges: evenly along the cube edges -------------------------------------
    for (int k = 0; k < 12; ++k)
    {
        const auto& path =
            cutter_.primaryEdges()[static_cast<std::size_t>(region.edges[static_cast<std::size_t>(k)])].path;
        const int axis = VoxelMeshCutter::boxEdgeAxis(k);
        const Vec3 start = cubeCorner(VoxelMeshCutter::boxEdgeCorner(k));
        const double steps = static_cast<double>(path.size() - 1);
        for (std::size_t s = 0; s < path.size(); ++s)
        {
            const int i = localNode(path[s], "an edge path");
            if (kinds_[static_cast<std::size_t>(i)] != Corner)
                kinds_[static_cast<std::size_t>(i)] = EdgeNode;
            Vec3 p = start;
            p[axis] = static_cast<double>(s) / steps; // the edge goes from 0 to 1 along `axis`
            for (int a = 0; a < 3; ++a)
                constrain(i, a, p[a]);
        }
    }

    // --- 3. Sides: one coordinate per skin quad ------------------------------------
    const MeshRegionBoundaries& skin = region.region->boundaries();
    std::vector<int> skinNode(skin.pointCount());
    for (std::size_t p = 0; p < skin.pointCount(); ++p)
    {
        skinNode[p] = localNode(skin.pointCorner(static_cast<QuadMesh::PointId>(p)), "a skin point");
        if (kinds_[static_cast<std::size_t>(skinNode[p])] == Interior)
            kinds_[static_cast<std::size_t>(skinNode[p])] = Surface;
    }
    for (std::size_t q = 0; q < skin.quadCount(); ++q)
    {
        const int side = region.skinFaces[q];
        for (const QuadMesh::PointId p : skin.quad(static_cast<QuadMesh::QuadId>(q)))
            constrain(skinNode[static_cast<std::size_t>(p)], side / 2, side % 2);
    }

    // --- 4. Surface Laplacian on the skin ---------------------------------------------
    // Q1 stiffness of a square, whatever its size: 2/3 on the diagonal, -1/6
    // between edge neighbours, -1/3 between opposite corners.
    {
        Eigen::Matrix4d quadK;
        quadK << 4, -1, -2, -1, -1, 4, -1, -2, -2, -1, 4, -1, -1, -2, -1, 4;
        quadK /= 6.0;

        const std::size_t sn = skin.pointCount();
        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(skin.quadCount() * 16);
        for (const auto& quad : skin.quads())
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    triplets.emplace_back(quad[static_cast<std::size_t>(i)],
                                          quad[static_cast<std::size_t>(j)], quadK(i, j));
        Eigen::SparseMatrix<double> K(static_cast<Eigen::Index>(sn), static_cast<Eigen::Index>(sn));
        K.setFromTriplets(triplets.begin(), triplets.end());
        K.makeCompressed();

        for (int a = 0; a < 3; ++a)
        {
            std::vector<bool> f(sn);
            std::vector<double> x(sn);
            for (std::size_t p = 0; p < sn; ++p)
            {
                f[p] = fixed[static_cast<std::size_t>(a)][static_cast<std::size_t>(skinNode[p])];
                x[p] = value[static_cast<std::size_t>(a)][static_cast<std::size_t>(skinNode[p])];
            }
            solveHarmonic(K, f, x);
            for (std::size_t p = 0; p < sn; ++p)
                if (f[p])
                    constrain(skinNode[p], a, x[p]);
        }
    }

    // --- 5. Volume Laplacian --------------------------------------------------------
    {
        // Voxels are all the same box: one element matrix for all.
        std::array<Vec3, 8> X;
        for (int i = 0; i < 8; ++i)
            X[static_cast<std::size_t>(i)] =
                Vec3(kHexCorners[i][0], kHexCorners[i][1], kHexCorners[i][2]).cwiseProduct(mesh.voxelSize());
        const Eigen::Matrix<double, 8, 8> Ke = hexStiffness(X);

        std::vector<Eigen::Triplet<double>> triplets;
        triplets.reserve(hexes_.size() * 64);
        for (const Hex& hex : hexes_)
            for (int i = 0; i < 8; ++i)
                for (int j = 0; j < 8; ++j)
                    triplets.emplace_back(hex[static_cast<std::size_t>(i)],
                                          hex[static_cast<std::size_t>(j)], Ke(i, j));
        Eigen::SparseMatrix<double> K(static_cast<Eigen::Index>(n), static_cast<Eigen::Index>(n));
        K.setFromTriplets(triplets.begin(), triplets.end());
        K.makeCompressed();

        for (int a = 0; a < 3; ++a)
        {
            const std::size_t free = solveHarmonic(K, fixed[static_cast<std::size_t>(a)],
                                                   value[static_cast<std::size_t>(a)]);
            if (free > 0)
                throw CubifierError(where + ": " + std::to_string(free) +
                                    " node(s) not connected to any constraint");
        }
    }

    uvw_.resize(n);
    for (std::size_t i = 0; i < n; ++i)
        uvw_[i] = Vec3(value[0][i], value[1][i], value[2][i]);

    // --- Quality: Jacobian of world -> parametric at each hexahedron's center ------
    const Eigen::Matrix<double, 8, 3> dN = shapeGradients(0, 0, 0);
    const double voxelVolume = mesh.voxelSize().prod();
    jacobians_.reserve(hexes_.size());
    for (const Hex& hex : hexes_)
    {
        Eigen::Matrix3d Jx = Eigen::Matrix3d::Zero(), Ju = Eigen::Matrix3d::Zero();
        for (int i = 0; i < 8; ++i)
        {
            const int id = hex[static_cast<std::size_t>(i)];
            Jx.noalias() += nodePosition(id) * dN.row(i);
            Ju.noalias() += uvw_[static_cast<std::size_t>(id)] * dN.row(i);
        }
        // d(uvw)/dx = Ju Jx^-1, scaled by the hexahedron's volume.
        jacobians_.push_back(Ju.determinant() / Jx.determinant() * voxelVolume);
    }

    // --- Quality: scaled Jacobian (corners + center) and distortion (Gauss points)
    // Reference points: the 8 corners, then the center.
    std::array<Eigen::Matrix<double, 8, 3>, 9> atPoints;
    for (int i = 0; i < 8; ++i)
        atPoints[static_cast<std::size_t>(i)] = shapeGradients(
            2.0 * kHexCorners[i][0] - 1.0, 2.0 * kHexCorners[i][1] - 1.0, 2.0 * kHexCorners[i][2] - 1.0);
    atPoints[8] = dN;
    const double g = 1.0 / std::sqrt(3.0);
    std::array<Eigen::Matrix<double, 8, 3>, 8> atGauss;
    for (int i = 0; i < 8; ++i)
        atGauss[static_cast<std::size_t>(i)] = shapeGradients(
            g * (2.0 * kHexCorners[i][0] - 1.0), g * (2.0 * kHexCorners[i][1] - 1.0),
            g * (2.0 * kHexCorners[i][2] - 1.0));

    auto jacobianAt = [&](const Hex& hex, const Eigen::Matrix<double, 8, 3>& grad, bool param) {
        Eigen::Matrix3d J = Eigen::Matrix3d::Zero();
        for (int i = 0; i < 8; ++i)
        {
            const int id = hex[static_cast<std::size_t>(i)];
            J.noalias() += (param ? uvw_[static_cast<std::size_t>(id)] : nodePosition(id)) * grad.row(i);
        }
        return J;
    };

    scaledJacobians_.reserve(hexes_.size());
    distortions_.reserve(hexes_.size());
    maxDistortion_ = -std::numeric_limits<double>::infinity();
    for (const Hex& hex : hexes_)
    {
        double scaled = 1.0;
        for (const auto& grad : atPoints)
        {
            const Eigen::Matrix3d J = jacobianAt(hex, grad, true);
            const double norms = J.col(0).norm() * J.col(1).norm() * J.col(2).norm();
            // A zero-length column means a collapsed hexahedron: worst quality.
            scaled = std::min(scaled, norms > 0.0 ? J.determinant() / norms : -1.0);
        }
        scaledJacobians_.push_back(scaled);

        std::array<double, 8> d{};
        for (std::size_t i = 0; i < 8; ++i)
        {
            // det(d(uvw)/dx) = det(d(uvw)/dxi) / det(dx/dxi)
            d[i] = jacobianAt(hex, atGauss[i], true).determinant() /
                   jacobianAt(hex, atGauss[i], false).determinant();
            maxDistortion_ = std::max(maxDistortion_, d[i]);
        }
        distortions_.push_back(d);
    }
}
