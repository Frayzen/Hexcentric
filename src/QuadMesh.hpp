#pragma once

#include <Eigen/Core>

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>

/// A surface made of quads: shared points, and quads referencing 4 of them.
///
/// Each quad carries an integer group, e.g. the cut that created it. Corners
/// are listed counter-clockwise around the quad's normal.
class QuadMesh
{
public:
    using Vec3 = Eigen::Vector3d;
    using PointId = std::int32_t;
    using QuadId = std::int32_t;
    using Quad = std::array<PointId, 4>;

    PointId addPoint(const Vec3& p)
    {
        points_.push_back(p);
        return static_cast<PointId>(points_.size() - 1);
    }

    QuadId addQuad(const Quad& quad, std::int32_t group = 0)
    {
        for (const PointId p : quad)
            assert(p >= 0 && static_cast<std::size_t>(p) < points_.size());
        quads_.push_back(quad);
        groups_.push_back(group);
        return static_cast<QuadId>(quads_.size() - 1);
    }

    std::size_t pointCount() const { return points_.size(); }
    std::size_t quadCount() const { return quads_.size(); }
    bool empty() const { return quads_.empty(); }

    const Vec3& point(PointId id) const { return points_[static_cast<std::size_t>(id)]; }
    const Quad& quad(QuadId id) const { return quads_[static_cast<std::size_t>(id)]; }
    std::int32_t group(QuadId id) const { return groups_[static_cast<std::size_t>(id)]; }

    const std::vector<Vec3>& points() const { return points_; }
    const std::vector<Quad>& quads() const { return quads_; }
    const std::vector<std::int32_t>& groups() const { return groups_; }

    void clear()
    {
        points_.clear();
        quads_.clear();
        groups_.clear();
    }

private:
    std::vector<Vec3> points_;
    std::vector<Quad> quads_;
    std::vector<std::int32_t> groups_; // per quad
};
