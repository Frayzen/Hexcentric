#pragma once

#include "VoxelField.hpp"
#include "VoxelFieldTraits.hpp"
#include "VoxelMesh.hpp"

#include <vtkAOSDataArrayTemplate.h>
#include <vtkCellData.h>
#include <vtkNew.h>
#include <vtkSmartPointer.h>
#include <vtkUnstructuredGrid.h>

#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/// Writes a VoxelMesh and any number of VoxelFields defined on it to a VTK
/// unstructured grid file (.vtu), readable by ParaView.
///
/// Each exported voxel becomes a hexahedron cell: all voxels in id order, or a
/// given subset in the given order. Empty grid cells are not written. The
/// voxel ids are exported as a cell array, and each field as another cell
/// array holding the field's value at each voxel. A field can
/// hold any type with a VoxelFieldTraits specialization: scalars, enums,
/// fixed-size Eigen vectors/matrices, std::array, or your own types.
///
///     VoxelExporter exporter(mesh);
///     exporter.addField("distance", distance)   // VoxelField<double>
///             .addField("normal", normals)      // VoxelField<Eigen::Vector3d>
///             .write("out.vtu");
///
/// The mesh must outlive the exporter.
class VoxelExporter
{
public:
    /// `idFieldName` is the name under which the voxel ids are exported.
    explicit VoxelExporter(const VoxelMesh& mesh, const std::string& idFieldName = "voxelId");

    /// Exports only `voxels` (e.g. the voxels of a region), cell n being
    /// voxels[n].
    VoxelExporter(const VoxelMesh& mesh, std::vector<VoxelId> voxels,
                  const std::string& idFieldName = "voxelId");

    /// Adds (or replaces) a field. The data is copied immediately, so the field
    /// does not need to outlive the exporter. Throws std::invalid_argument if
    /// the field's dimensions differ from the mesh's.
    template <typename T>
    VoxelExporter& addField(const std::string& name, const VoxelField<T>& field);

    bool hasField(const std::string& name) const;
    void removeField(const std::string& name);

    /// Writes the voxels and all fields to `path` as a compressed binary .vtu
    /// file. Throws std::runtime_error on failure.
    void write(const std::string& path) const;

    /// The assembled VTK dataset, e.g. to render it directly.
    vtkUnstructuredGrid* grid() const { return grid_; }

private:
    void buildGeometry();

    /// Adds a cell array called `name` holding value(id) for every exported voxel.
    template <typename T, typename Get>
    void addArray(const std::string& name, Get&& value);

    const VoxelMesh& mesh_;
    std::vector<VoxelId> voxels_; // exported voxels; cell n is voxels_[n]
    vtkSmartPointer<vtkUnstructuredGrid> grid_;
};

inline VoxelExporter::VoxelExporter(const VoxelMesh& mesh, std::vector<VoxelId> voxels,
                                    const std::string& idFieldName)
    : mesh_(mesh), voxels_(std::move(voxels)), grid_(vtkSmartPointer<vtkUnstructuredGrid>::New())
{
    for (const VoxelId v : voxels_)
        if (!mesh_.isValid(v))
            throw std::invalid_argument("VoxelExporter: invalid voxel id " + std::to_string(v));
    buildGeometry();
    addArray<VoxelId>(idFieldName, [](VoxelId id) { return id; });
}

inline VoxelExporter::VoxelExporter(const VoxelMesh& mesh, const std::string& idFieldName)
    : VoxelExporter(mesh,
                    [&] {
                        std::vector<VoxelId> all(static_cast<std::size_t>(mesh.voxelCount()));
                        std::iota(all.begin(), all.end(), VoxelId{0});
                        return all;
                    }(),
                    idFieldName)
{
}

template <typename T>
VoxelExporter& VoxelExporter::addField(const std::string& name, const VoxelField<T>& field)
{
    if (!field.matches(mesh_))
        throw std::invalid_argument("VoxelExporter: field '" + name +
                                    "' does not have the mesh's dimensions");
    addArray<T>(name, [&](VoxelId id) -> const T& { return field(mesh_.position(id)); });
    return *this;
}

template <typename T, typename Get>
void VoxelExporter::addArray(const std::string& name, Get&& value)
{
    using Traits = VoxelFieldTraits<T>;
    using Component = typename Traits::Component;

    const vtkIdType count = static_cast<vtkIdType>(voxels_.size());

    vtkNew<vtkAOSDataArrayTemplate<Component>> array;
    array->SetName(name.c_str());
    array->SetNumberOfComponents(Traits::components);
    array->SetNumberOfTuples(count);

    Component* dst = array->GetPointer(0);
    for (vtkIdType n = 0; n < count; ++n)
        Traits::write(value(voxels_[static_cast<std::size_t>(n)]), dst + n * Traits::components);

    // AddArray replaces any existing array with the same name.
    grid_->GetCellData()->AddArray(array);
}
