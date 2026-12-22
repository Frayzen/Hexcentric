#pragma once

#include "CellMesh.hpp"
#include "DataField.hpp"
#include "VtuGrid.hpp"

#include <Eigen/Core>

#include <string>
#include <vector>

// Writers of simple shapes as .vtu files. Fields are cell fields: they must
// have one tuple per cell, or std::invalid_argument is thrown. Write failures
// throw std::runtime_error.

using Polyline = std::vector<Eigen::Vector3d>;

/// One VTK cell per cell of `mesh`, its groups exported as a cell field called `groupName`.
template <int N>
void writeCellMesh(const CellMesh<N>& mesh, const std::string& path,
                   const std::string& groupName = "group", const std::vector<IntField>& fields = {})
{
    VtuGrid grid = makeVtuGrid(mesh.points(), mesh.cells());
    grid.addCellField(IntField(groupName, mesh.groups()));
    for (const IntField& field : fields)
        grid.addCellField(field);
    grid.write(path);
}

/// One VTK_POLY_LINE cell per polyline.
void writePolylines(const std::vector<Polyline>& lines, const std::string& path,
                    const std::vector<IntField>& fields = {}, const std::vector<RealField>& realFields = {});

/// One VTK_VERTEX cell per point.
void writePoints(const std::vector<Eigen::Vector3d>& points, const std::string& path,
                 const std::vector<IntField>& fields = {}, const std::vector<RealField>& realFields = {});
