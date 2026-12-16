#pragma once

#include "DataField.hpp"
#include "VoxelField.hpp"
#include "VoxelFieldTraits.hpp"
#include "VoxelMesh.hpp"
#include "VtuGrid.hpp"

#include <stdexcept>
#include <string>
#include <vector>

/// Writes voxels of a VoxelMesh as hexahedra in a .vtu file, with VoxelFields
/// sampled at those voxels as cell fields.
///
/// Exports every voxel in id order, or a given subset in the given order. The
/// voxel ids are exported as a cell field too. A VoxelField can hold any type
/// with a VoxelFieldTraits specialization.
///
///     VoxelExporter(mesh).addField("distance", distance).write("out.vtu");
///
/// The mesh must outlive the exporter.
class VoxelExporter
{
public:
    explicit VoxelExporter(const VoxelMesh& mesh, const std::string& idFieldName = "voxelId");
    /// Throws std::invalid_argument for an invalid voxel id.
    VoxelExporter(const VoxelMesh& mesh, std::vector<VoxelId> voxels,
                  const std::string& idFieldName = "voxelId");

    /// Throws std::invalid_argument if the field does not have the mesh's dimensions.
    template <typename T>
    VoxelExporter& addField(const std::string& name, const VoxelField<T>& field);
    /// A field with one tuple per exported voxel, in export order.
    template <typename T>
    VoxelExporter& addField(const DataField<T>& field);

    void write(const std::string& path) const { grid_.write(path); }

    vtkUnstructuredGrid* grid() const { return grid_.grid(); }

private:
    const VoxelMesh& mesh_;
    std::vector<VoxelId> voxels_;
    VtuGrid grid_;
};

template <typename T>
VoxelExporter& VoxelExporter::addField(const std::string& name, const VoxelField<T>& field)
{
    using Traits = VoxelFieldTraits<T>;
    if (!field.matches(mesh_))
        throw std::invalid_argument("VoxelExporter: field '" + name +
                                    "' does not have the mesh's dimensions");

    DataField<typename Traits::Component> sampled(name, {}, Traits::components);
    sampled.values.resize(voxels_.size() * Traits::components);
    for (std::size_t n = 0; n < voxels_.size(); ++n)
        Traits::write(field(mesh_.position(voxels_[n])), &sampled.values[n * Traits::components]);
    return addField(sampled);
}

template <typename T>
VoxelExporter& VoxelExporter::addField(const DataField<T>& field)
{
    grid_.addCellField(field);
    return *this;
}
