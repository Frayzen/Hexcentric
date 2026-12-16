#include "cubifier.hpp"
#include "voxel_mesh.hpp"
#include <array>
#include <cassert>
#include <vector>

#include "shape_functions.hpp"

void Cubifier::computeHeuristics() {
  hexToDistorsion.clear();
  hexToScaledJacobian.clear();

  hexToDistorsion.reserve(hexes.size());
  hexToScaledJacobian.reserve(hexes.size());

  // Add hexahedral cells.
  double globalMaxDistorsion = 0;
  size_t hexId = 0;
  for (const auto &hex : hexes) {
    std::array<Vertex, 8> hexNodes;
    size_t localNodeId = 0;
    for (const auto nodeId : hex)
      hexNodes[localNodeId++] = vertices[nodeId];

    auto getScaledJacobianAt = [&](const Vertex &evaluateNode) {
      Eigen::Matrix3d jacobian = computeHexaJacobian(hexNodes, evaluateNode);
      double detJacobian = jacobian.determinant();
      double minScaledJacobianValue = INFINITY;
      for (size_t col = 0; col < 3; col++)
        detJacobian /= jacobian.col(col).norm();
      assert(detJacobian != INFINITY);
      return detJacobian;
    };

    double minDistorsion = INFINITY;
    Eigen::Matrix3d jacobian;
    for (Voxel evaluateNode : signedHexOffsets) {
      jacobian = computeHexaJacobian(hexNodes,
                                     evaluateNode.cast<double>() * gaussValue);
      double scaledJacobian = jacobian.determinant();
      minDistorsion = std::min(minDistorsion, jacobian.determinant());
    }
    hexToDistorsion.push_back(minDistorsion);
    globalMaxDistorsion = std::max(globalMaxDistorsion, minDistorsion);

    jacobian = computeHexaJacobian(hexNodes);
    hexToJacDet.push_back(jacobian.determinant());

    double minScaledJacobian = INFINITY;
    for (Voxel evaluateNode : signedHexOffsets) {
      auto scaledJacobian = getScaledJacobianAt(evaluateNode.cast<double>());
      if (scaledJacobian > minScaledJacobian)
        continue;
      minScaledJacobian = scaledJacobian;
    }
    hexToScaledJacobian.push_back(minScaledJacobian);

    Axis cutAxis = NO_AXIS;
    double maxDeviatoricNorm = 0;
    for (Axis a = 0; a < DIMENSION; a++) {
      if (!region.voxelMesh.canCut(hexToVoxel[hexId], a))
        continue;
      Vertex baseVector = Vertex::Zero();
      baseVector[a] = 1;
      Vertex col = jacobian.col(a);
      double deviatoricNorm = (col / col[a] - baseVector).norm();
      if (deviatoricNorm > maxDeviatoricNorm) {
        maxDeviatoricNorm = deviatoricNorm;
        cutAxis = a;
      }
    }
    hexToAxis.push_back(cutAxis);
    hexId++;
  }

  for (size_t i = 0; i < hexToScaledJacobian.size(); i++) {
    hexToDistorsion[i] /= globalMaxDistorsion;

    double minScaling = INFINITY;
    for (const auto nodeId : hexes[i]) {
      Vertex vertex = vertices[nodeId];
      // we use f(x,y,z) = 2^(1/n) (x y z (1-x) (1-y) (1-z))^(1/(6n))
      size_t n = 10;
      double scaling = pow(2, 1.0 / n) *
                       pow(((Vertex::Ones() - vertex).prod() * vertex.prod()),
                           1.0 / (6 * n));
      if (scaling < minScaling)
        minScaling = scaling;
    }

    if (hexToAxis[i] == NO_AXIS)
      hexToValue.push_back(INFINITY);
    else
      hexToValue.push_back((1 + hexToDistorsion[i] + hexToScaledJacobian[i]) /
                           (2 * minScaling));
  }
}
