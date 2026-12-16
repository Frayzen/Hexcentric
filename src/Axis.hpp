#pragma once

#include <array>
#include <cstdint>

enum class Axis : int
{
    X = 0,
    Y = 1,
    Z = 2,
};

inline constexpr std::array<Axis, 3> allAxes{Axis::X, Axis::Y, Axis::Z};

constexpr int axisIndex(Axis axis) { return static_cast<int>(axis); }
constexpr Axis axisFromIndex(int index) { return static_cast<Axis>(index); }
constexpr char axisName(Axis axis) { return "XYZ"[axisIndex(axis)]; }
constexpr bool isValidAxis(Axis axis) { return axisIndex(axis) >= 0 && axisIndex(axis) < 3; }

/// Side of a cell or box along an axis: 2 * axis + (dir > 0), dir being -1 or +1.
constexpr int sideIndex(Axis axis, int dir) { return 2 * axisIndex(axis) + (dir > 0 ? 1 : 0); }

/// A set of axes, combinable with |, e.g. AxisMask::X | AxisMask::Z.
enum class AxisMask : std::uint8_t
{
    None = 0,
    X = 1 << 0,
    Y = 1 << 1,
    Z = 1 << 2,
    XY = X | Y,
    XZ = X | Z,
    YZ = Y | Z,
    All = X | Y | Z,
};

constexpr AxisMask operator|(AxisMask a, AxisMask b)
{
    return static_cast<AxisMask>(static_cast<std::uint8_t>(a) | static_cast<std::uint8_t>(b));
}
constexpr AxisMask operator&(AxisMask a, AxisMask b)
{
    return static_cast<AxisMask>(static_cast<std::uint8_t>(a) & static_cast<std::uint8_t>(b));
}
constexpr AxisMask toMask(Axis axis) { return static_cast<AxisMask>(1 << axisIndex(axis)); }
constexpr bool hasAxis(AxisMask mask, Axis axis) { return (mask & toMask(axis)) != AxisMask::None; }
constexpr AxisMask allAxesExcept(Axis axis)
{
    return static_cast<AxisMask>(static_cast<std::uint8_t>(AxisMask::All) &
                                 ~static_cast<std::uint8_t>(toMask(axis)));
}

/// Which cells count as neighbours of a cell.
enum class Connectivity : int
{
    Face = 1,   //  6 neighbours: offset along one axis
    Edge = 2,   // 18 neighbours: offset along up to two axes
    Vertex = 3, // 26 neighbours: offset along up to three axes
};
