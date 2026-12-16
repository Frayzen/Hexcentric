#pragma once

#include "CellField.hpp"

#include <Eigen/Core>

#include <string>
#include <vector>

/// A polyline: its points, in order.
using Polyline = std::vector<Eigen::Vector3d>;

/// Writes polylines to `path` as a compressed binary .vtu file (one
/// VTK_POLY_LINE cell per polyline), readable by ParaView, with `fields` as
/// integer cell arrays. Throws std::invalid_argument if a field does not have
/// one cell per polyline, and std::runtime_error on failure.
void writePolylines(const std::vector<Polyline>& lines, const std::string& path,
                    const std::vector<CellField>& fields = {});

/// Writes points to `path` as a compressed binary .vtu file (one VTK_VERTEX
/// cell per point), with `fields` as integer cell arrays. Same errors as
/// writePolylines.
void writePoints(const std::vector<Eigen::Vector3d>& points, const std::string& path,
                 const std::vector<CellField>& fields = {});
