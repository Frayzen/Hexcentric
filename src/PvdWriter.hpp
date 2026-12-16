#pragma once

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

/// Writes a ParaView collection (.pvd) of `count` parts.
///
/// For `out/name.pvd`, part i is written by writePart(i, path) to
/// `out/name/name_<i>.vtu`, and listed in the .pvd as part i.
template <typename WritePart>
void writePvd(const std::string& pvdPath, std::size_t count, WritePart&& writePart)
{
    namespace fs = std::filesystem;

    const fs::path pvd(pvdPath);
    const std::string stem = pvd.stem().string();
    const fs::path dir = pvd.parent_path() / stem; // parts live next to the .pvd
    fs::create_directories(dir);

    std::ofstream out(pvd);
    if (!out)
        throw std::runtime_error("writePvd: cannot write '" + pvdPath + "'");
    out << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
        << "  <Collection>\n";

    for (std::size_t i = 0; i < count; ++i)
    {
        const std::string file = stem + "_" + std::to_string(i) + ".vtu";
        writePart(i, (dir / file).string());
        // Paths in a .pvd are relative to the .pvd itself.
        out << "    <DataSet timestep=\"0\" group=\"\" part=\"" << i << "\" file=\""
            << (fs::path(stem) / file).generic_string() << "\"/>\n";
    }

    out << "  </Collection>\n"
        << "</VTKFile>\n";
    if (!out)
        throw std::runtime_error("writePvd: failed to write '" + pvdPath + "'");
}
