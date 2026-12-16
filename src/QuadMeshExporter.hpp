#pragma once

#include "CellField.hpp"
#include "QuadMesh.hpp"

#include <string>
#include <vector>

/// Writes a QuadMesh to `path` as a compressed binary .vtu file (one VTK_QUAD
/// cell per quad), readable by ParaView. Quad groups are exported as an
/// integer cell array called `groupName`, followed by `fields`. Throws
/// std::invalid_argument if a field does not have one cell per quad, and
/// std::runtime_error on failure.
void writeQuadMesh(const QuadMesh& mesh, const std::string& path,
                   const std::string& groupName = "group",
                   const std::vector<CellField>& fields = {});
