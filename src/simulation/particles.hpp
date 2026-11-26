#pragma once

#include <Eigen/Core>
#include <cstddef>

#include "grid.hpp"
#include "mesh.hpp"

// All markers represent liquid; FULL/SURFACE are grid-cell classifications.
struct Particles {
    Eigen::MatrixXf positions;

    Particles() = default;
    Particles(const Grid& grid, const Mesh& mesh);

    constexpr auto size() const -> std::size_t { return positions.rows(); }
};
