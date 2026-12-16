#include "cubifier.hpp"

#include <Eigen/Dense>
#include <Eigen/LU>
#include <Eigen/QR>
#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkDoubleArray.h>
#include <vtkHexahedron.h>
#include <vtkIntArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>

void Cubifier::exportProjection(std::string filename,
                                double discretization) const {

  if (!std::isfinite(discretization) || discretization <= 0.0) {
    throw std::invalid_argument("Discretization must be finite and positive.");
  }

  if (filename.empty()) {
    throw std::invalid_argument("Output filename cannot be empty.");
  }

  if (hexes.empty()) {
    throw std::runtime_error("Cannot export an empty hexahedral mesh.");
  }

  if (hexToVoxel.size() != hexes.size()) {
    throw std::runtime_error("hexToVoxel and hexes must have the same size.");
  }

  constexpr double machineTolerance = std::numeric_limits<double>::epsilon();

  constexpr int maxIterations = 100;
  constexpr int maxBacktracking = 20;

  constexpr std::size_t maxGridPoints = 100000000;

  const Vertex offset = region.parametricOffset.cast<double>();

  const Vertex domainMin = offset;
  const Vertex domainMax = offset + Vertex::Ones();

  // VTK hexahedron ordering.
  constexpr int signs[8][3] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1},
                               {-1, 1, -1},  {-1, -1, 1}, {1, -1, 1},
                               {1, 1, 1},    {-1, 1, 1}};

  // ------------------------------------------------------------
  // Generate Cartesian sampling coordinates.
  // ------------------------------------------------------------

  std::array<std::vector<double>, 3> coordinates;

  for (int axis = 0; axis < 3; ++axis) {

    const double count = std::ceil(1.0 / discretization);

    if (!std::isfinite(count) ||
        count + 1.0 > static_cast<double>(maxGridPoints)) {

      throw std::runtime_error("Discretization produces too many grid points.");
    }

    const std::size_t intervals = static_cast<std::size_t>(count);

    coordinates[axis].reserve(intervals + 1);

    for (std::size_t i = 0; i <= intervals; ++i) {

      const double x =
          domainMin[axis] + static_cast<double>(i) * discretization;

      if (x >= domainMax[axis]) {
        break;
      }

      coordinates[axis].push_back(x);
    }

    if (coordinates[axis].empty() ||
        coordinates[axis].back() < domainMax[axis]) {

      coordinates[axis].push_back(domainMax[axis]);

    } else {

      coordinates[axis].back() = domainMax[axis];
    }
  }

  const vtkIdType nx = static_cast<vtkIdType>(coordinates[0].size());

  const vtkIdType ny = static_cast<vtkIdType>(coordinates[1].size());

  const vtkIdType nz = static_cast<vtkIdType>(coordinates[2].size());

  if (nx < 2 || ny < 2 || nz < 2) {
    throw std::runtime_error("The sampling grid must contain at least two "
                             "points along each axis.");
  }

  if (static_cast<std::size_t>(nx) >
          maxGridPoints / static_cast<std::size_t>(ny) ||
      static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny) >
          maxGridPoints / static_cast<std::size_t>(nz)) {

    throw std::runtime_error(
        "Generated grid exceeds the maximum allowed size.");
  }

  const std::size_t numberOfPoints = static_cast<std::size_t>(nx) *
                                     static_cast<std::size_t>(ny) *
                                     static_cast<std::size_t>(nz);

  // ------------------------------------------------------------
  // Trilinear hexahedron mapping and Jacobian.
  // Parametric coordinates belong to [0,1]^3.
  // ------------------------------------------------------------

  auto evaluateHex = [&](const std::array<Vertex, 8> &nodes, const Vertex &uvw,
                         Vertex &position, Eigen::Matrix3d &J) {
    const double xi = uvw.x();
    const double eta = uvw.y();
    const double zeta = uvw.z();

    position.setZero();
    J.setZero();

    for (int i = 0; i < 8; ++i) {

      const double a = signs[i][0];
      const double b = signs[i][1];
      const double c = signs[i][2];

      const double fx = a > 0 ? xi : 1.0 - xi;

      const double fy = b > 0 ? eta : 1.0 - eta;

      const double fz = c > 0 ? zeta : 1.0 - zeta;

      const double N = fx * fy * fz;

      const double dN_dxi = a * fy * fz;
      const double dN_deta = b * fx * fz;
      const double dN_dzeta = c * fx * fy;

      const Vertex gradient(dN_dxi, dN_deta, dN_dzeta);

      position += N * nodes[i];

      J += nodes[i] * gradient.transpose();
    }
  };

  // ------------------------------------------------------------
  // Inverse trilinear mapping.
  // Multiple initial guesses and damped Newton iteration.
  // ------------------------------------------------------------

  auto invertHex = [&](const std::array<Vertex, 8> &nodes, const Vertex &point,
                       Vertex &uvw) -> bool {
    Vertex bboxMin = Vertex::Constant(std::numeric_limits<double>::max());

    Vertex bboxMax = Vertex::Constant(std::numeric_limits<double>::lowest());

    for (const auto &node : nodes) {

      bboxMin = bboxMin.cwiseMin(node);
      bboxMax = bboxMax.cwiseMax(node);
    }

    const double scale = std::max((bboxMax - bboxMin).norm(),
                                  std::numeric_limits<double>::min());

    const double physicalTolerance =
        1e-10 * scale + 64.0 * machineTolerance * std::max(scale, point.norm());

    const double parametricTolerance = 1e-8;

    // Initial guesses.
    const std::array<Vertex, 9> guesses = {

        Vertex(0.5, 0.5, 0.5),

        Vertex(0.25, 0.25, 0.25), Vertex(0.75, 0.25, 0.25),
        Vertex(0.25, 0.75, 0.25), Vertex(0.75, 0.75, 0.25),

        Vertex(0.25, 0.25, 0.75), Vertex(0.75, 0.25, 0.75),
        Vertex(0.25, 0.75, 0.75), Vertex(0.75, 0.75, 0.75)};

    double bestError = std::numeric_limits<double>::max();

    Vertex bestUVW = Vertex::Constant(0.5);

    auto checkSolution = [&](const Vertex &candidate) -> bool {
      if (!candidate.allFinite()) {
        return false;
      }

      Vertex position;
      Eigen::Matrix3d J;

      evaluateHex(nodes, candidate, position, J);

      const double error = (position - point).norm();

      if (!std::isfinite(error)) {
        return false;
      }

      if (error < bestError) {
        bestError = error;
        bestUVW = candidate;
      }

      if (error <= physicalTolerance &&
          (candidate.array() >= -parametricTolerance).all() &&
          (candidate.array() <= 1.0 + parametricTolerance).all()) {

        uvw = candidate;
        return true;
      }

      return false;
    };

    for (const auto &initialGuess : guesses) {

      Vertex candidate = initialGuess;

      for (int iteration = 0; iteration < maxIterations; ++iteration) {

        Vertex position;
        Eigen::Matrix3d J;

        evaluateHex(nodes, candidate, position, J);

        const Vertex residual = position - point;

        const double error = residual.norm();

        if (!std::isfinite(error)) {
          break;
        }

        if (error <= physicalTolerance) {

          if (checkSolution(candidate)) {
            return true;
          }

          break;
        }

        // Solve J * delta = residual.
        Eigen::ColPivHouseholderQR<Eigen::Matrix3d> qr(J);

        if (qr.rank() < 3) {
          break;
        }

        const Vertex delta = qr.solve(residual);

        if (!delta.allFinite()) {
          break;
        }

        bool accepted = false;

        double alpha = 1.0;

        for (int step = 0; step < maxBacktracking; ++step) {

          const Vertex next = candidate - alpha * delta;

          Vertex nextPosition;
          Eigen::Matrix3d nextJ;

          evaluateHex(nodes, next, nextPosition, nextJ);

          const double nextError = (nextPosition - point).norm();

          if (std::isfinite(nextError) && nextError < error) {

            candidate = next;
            accepted = true;
            break;
          }

          alpha *= 0.5;
        }

        if (!accepted) {
          break;
        }
      }

      if (checkSolution(candidate)) {
        return true;
      }
    }

    // --------------------------------------------------------
    // Recovery: bounded numerical optimization.
    //
    // A projected gradient-like iteration is used to improve
    // the best parametric candidate without leaving [0,1]^3.
    // --------------------------------------------------------

    Vertex candidate = bestUVW.cwiseMax(0.0).cwiseMin(1.0);

    double previousError = std::numeric_limits<double>::max();

    for (int iteration = 0; iteration < maxIterations; ++iteration) {

      Vertex position;
      Eigen::Matrix3d J;

      evaluateHex(nodes, candidate, position, J);

      const Vertex residual = position - point;

      const double error = residual.norm();

      if (!std::isfinite(error)) {
        break;
      }

      if (error <= physicalTolerance) {

        if (checkSolution(candidate)) {
          return true;
        }
      }

      // Solve the least-squares normal equations.
      const Eigen::Matrix3d normal = J.transpose() * J;

      const Vertex gradient = J.transpose() * residual;

      Eigen::Matrix3d regularized = normal;

      const double regularization = 1e-12 * std::max(normal.norm(), 1.0);

      regularized.diagonal().array() += regularization;

      Eigen::LDLT<Eigen::Matrix3d> ldlt(regularized);

      if (ldlt.info() != Eigen::Success) {
        break;
      }

      const Vertex delta = ldlt.solve(gradient);

      if (!delta.allFinite()) {
        break;
      }

      bool accepted = false;

      double alpha = 1.0;

      for (int step = 0; step < maxBacktracking; ++step) {

        const Vertex next =
            (candidate - alpha * delta).cwiseMax(0.0).cwiseMin(1.0);

        Vertex nextPosition;
        Eigen::Matrix3d nextJ;

        evaluateHex(nodes, next, nextPosition, nextJ);

        const double nextError = (nextPosition - point).norm();

        if (std::isfinite(nextError) && nextError < error) {

          candidate = next;
          accepted = true;
          break;
        }

        alpha *= 0.5;
      }

      if (!accepted) {
        break;
      }

      if (std::abs(previousError - error) < machineTolerance * scale) {
        break;
      }

      previousError = error;
    }

    if (checkSolution(candidate)) {
      return true;
    }

    return false;
  };

  // ------------------------------------------------------------
  // Precompute hexahedra and bounding boxes.
  // ------------------------------------------------------------

  struct HexData {

    std::array<Vertex, 8> nodes;

    Vertex min;
    Vertex max;

    double scale;
  };

  std::vector<HexData> hexData;

  hexData.reserve(hexes.size());

  for (const auto &hex : hexes) {

    HexData data;

    data.min.setConstant(std::numeric_limits<double>::max());

    data.max.setConstant(std::numeric_limits<double>::lowest());

    for (int i = 0; i < 8; ++i) {

      if (hex[i] < 0 || static_cast<std::size_t>(hex[i]) >= vertices.size()) {

        throw std::runtime_error(
            "Hexahedron contains an invalid vertex index.");
      }

      data.nodes[i] = vertices[hex[i]].cast<double>() + offset;

      if (!data.nodes[i].allFinite()) {
        throw std::runtime_error("Hexahedron contains a non-finite vertex.");
      }

      data.min = data.min.cwiseMin(data.nodes[i]);

      data.max = data.max.cwiseMax(data.nodes[i]);
    }

    data.scale = std::max((data.max - data.min).norm(),
                          std::numeric_limits<double>::min());

    hexData.push_back(std::move(data));
  }

  // ------------------------------------------------------------
  // Create projected VTK points.
  // ------------------------------------------------------------

  vtkNew<vtkPoints> points;

  points->SetDataTypeToDouble();

  const vtkIdType totalPoints = static_cast<vtkIdType>(numberOfPoints);

  points->SetNumberOfPoints(totalPoints);

  auto pointId = [nx, ny](vtkIdType i, vtkIdType j, vtkIdType k) -> vtkIdType {
    return i + nx * (j + ny * k);
  };

  // ------------------------------------------------------------
  // Project Cartesian grid points into voxel coordinates.
  // ------------------------------------------------------------

  for (vtkIdType k = 0; k < nz; ++k) {

    for (vtkIdType j = 0; j < ny; ++j) {

      for (vtkIdType i = 0; i < nx; ++i) {

        const Vertex p(coordinates[0][i], coordinates[1][j], coordinates[2][k]);

        bool found = false;

        Vertex projected;

        double bestResidual = std::numeric_limits<double>::max();

        std::size_t bestHex = 0;

        for (std::size_t h = 0; h < hexData.size(); ++h) {

          const auto &data = hexData[h];

          const double bboxTolerance =
              1e-10 * data.scale +
              64.0 * machineTolerance * std::max(data.scale, p.norm());

          // Bounding-box rejection.
          if ((p.array() < data.min.array() - bboxTolerance).any() ||
              (p.array() > data.max.array() + bboxTolerance).any()) {

            continue;
          }

          Vertex uvw;

          if (!invertHex(data.nodes, p, uvw)) {
            continue;
          }

          uvw = uvw.cwiseMax(0.0).cwiseMin(1.0);

          const Vertex voxel = hexToVoxel[h].cast<double>() + uvw;

          if (!voxel.allFinite()) {
            continue;
          }

          projected = voxel;

          found = true;

          bestHex = h;

          break;
        }

        if (!found) {

          std::ostringstream message;

          message << "Could not find a hexahedron containing "
                  << "Cartesian point (" << p.x() << ", " << p.y() << ", "
                  << p.z() << ").";

          message << " Closest bounding-box candidates:";

          std::vector<std::pair<double, std::size_t>> distances;

          distances.reserve(hexData.size());

          for (std::size_t h = 0; h < hexData.size(); ++h) {

            const auto &data = hexData[h];

            const Vertex closest = p.cwiseMax(data.min).cwiseMin(data.max);

            distances.emplace_back((p - closest).norm(), h);
          }

          std::sort(distances.begin(), distances.end());

          const std::size_t count = std::min<std::size_t>(3, distances.size());

          for (std::size_t n = 0; n < count; ++n) {

            message << " [hex=" << distances[n].second
                    << ", bbox_distance=" << distances[n].first << "]";
          }

          throw std::runtime_error(message.str());
        }

        points->SetPoint(pointId(i, j, k), projected.x(), projected.y(),
                         projected.z());
      }
    }
  }

  // ------------------------------------------------------------
  // Construct Cartesian hexahedral connectivity.
  // ------------------------------------------------------------

  vtkNew<vtkUnstructuredGrid> grid;

  grid->SetPoints(points);

  for (vtkIdType k = 0; k < nz - 1; ++k) {

    for (vtkIdType j = 0; j < ny - 1; ++j) {

      for (vtkIdType i = 0; i < nx - 1; ++i) {

        vtkIdType ids[8] = {

            pointId(i, j, k),
            pointId(i + 1, j, k),
            pointId(i + 1, j + 1, k),
            pointId(i, j + 1, k),

            pointId(i, j, k + 1),
            pointId(i + 1, j, k + 1),
            pointId(i + 1, j + 1, k + 1),
            pointId(i, j + 1, k + 1)};

        grid->InsertNextCell(VTK_HEXAHEDRON, 8, ids);
      }
    }
  }

  // ------------------------------------------------------------
  // Export VTU.
  // ------------------------------------------------------------

  vtkNew<vtkXMLUnstructuredGridWriter> writer;

  writer->SetFileName(filename.c_str());

  writer->SetInputData(grid);

  writer->SetDataModeToBinary();

  if (writer->Write() != 1) {

    throw std::runtime_error("Failed to write projection to " + filename);
  }
}

void Cubifier::exportMesh(std::string filename) const {
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  points->SetNumberOfPoints(vertices.size());

  // Add vertices.
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    const auto &v = vertices[i] + region.parametricOffset.cast<double>();
    points->SetPoint(i, v.x(), v.y(), v.z());
  }

  // Create unstructured grid.
  vtkNew<vtkUnstructuredGrid> grid;
  grid->SetPoints(points);

  // Create alignment cell data.
  vtkNew<vtkIntArray> alignment;
  alignment->SetName("alignment");
  alignment->SetNumberOfComponents(1);

  bool computedHeuristics = !hexToScaledJacobian.empty();

  vtkNew<vtkIdList> pointIds;

  // Add hexahedral cells.
  size_t hexId = 0;
  for (const auto &hex : hexes) {
    pointIds->Reset();
    std::array<Vertex, 8> hexNodes;
    size_t localNodeId = 0;
    for (const auto nodeId : hex) {
      pointIds->InsertNextId(static_cast<vtkIdType>(nodeId));
      hexNodes[localNodeId++] = vertices[nodeId];
    }
    grid->InsertNextCell(VTK_HEXAHEDRON, pointIds);
    alignment->InsertNextValue(-1);
    hexId++;
  }

  // Add quadrilateral cells.
  for (const auto &quad : quads) {
    pointIds->Reset();

    for (const auto nodeId : quad) {
      pointIds->InsertNextId(static_cast<vtkIdType>(nodeId));
    }

    grid->InsertNextCell(VTK_QUAD, pointIds);

    // Determine quad alignment.
    const auto &v0 = vertices[quad[0]];

    int axis = -1;

    bool sameX = true;
    bool sameY = true;
    bool sameZ = true;

    for (const auto nodeId : quad) {
      const auto &v = vertices[nodeId];

      sameX &= (v.x() == v0.x());
      sameY &= (v.y() == v0.y());
      sameZ &= (v.z() == v0.z());
    }

    if (sameX) {
      axis = 0;
    } else if (sameY) {
      axis = 1;
    } else if (sameZ) {
      axis = 2;
    }

    alignment->InsertNextValue(axis);
  }

  auto addHeuristic = [&]<typename T>(const std::string &name,
                                      const std::vector<T> &values) {
    if (!computedHeuristics)
      return;
    vtkNew<vtkDoubleArray> array;
    array->SetName(name.c_str());
    array->SetNumberOfComponents(1);
    for (size_t hexId = 0; hexId < hexes.size(); hexId++)
      array->InsertNextValue(values[hexId]);
    for (size_t quadId = 0; quadId < quads.size(); quadId++)
      array->InsertNextValue(-1);
    grid->GetCellData()->AddArray(array);
  };
  addHeuristic("distorsion", hexToDistorsion);
  addHeuristic("jacobianDet", hexToJacDet);
  addHeuristic("scaledJacobian", hexToScaledJacobian);
  addHeuristic("heuristic", hexToValue);
  addHeuristic("cutAxisCandidate", hexToAxis);

  // Write VTU file.
  vtkNew<vtkXMLUnstructuredGridWriter> writer;
  writer->SetFileName(filename.c_str());
  writer->SetInputData(grid);
  writer->SetDataModeToBinary();

  if (writer->Write() != 1) {
    throw std::runtime_error("Failed to write mesh to " + filename);
  }
}
