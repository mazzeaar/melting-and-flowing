#include "grid.hpp"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <utility>

#include "boundary_conditions.hpp"
#include "core/exception.hpp"
#include "simulation/settings.hpp"

// ============================================================
// Grid::Config implementation

// ------------------------------------------------------------
// constructors
Grid::Config::Config(Eigen::Vector3f min_corner, Eigen::Vector3f physical_size,
                     Eigen::Vector3i extents)
    : _min_corner{min_corner},
      _physical_size{physical_size},
      _cell_extents{extents} {
    const auto all_finite =
        _min_corner.allFinite() && _physical_size.allFinite();
    const auto all_positive = (_physical_size.array() > 0).all() &&
                              (_cell_extents.array() >= 2).all();

    if (!all_finite || !all_positive) {
        throw core::Error(
            "Grid requires positive finite dimensions and at least 2 "
            "cells per axis");
    }
}

auto Grid::Config::Uniform(Eigen::Vector3f min_corner, float dx, int extents)
    -> Grid::Config {
    return Config{
        min_corner,
        Eigen::Vector3f::Constant(dx * extents),
        Eigen::Vector3i::Constant(extents),
    };
}

Grid::Config::Config(SimulationSettings::GridSettings settings)
    : Config{settings.origin,
             settings.cell_size * settings.cell_counts.cast<float>(),
             settings.cell_counts} {}

// ------------------------------------------------------------
// helpers

auto Grid::Config::min_corner() const -> Eigen::Vector3f { return _min_corner; }

auto Grid::Config::physical_size() const -> Eigen::Vector3f {
    return _physical_size;
}

auto Grid::Config::max_corner() const -> Eigen::Vector3f {
    return min_corner() + physical_size();
}

auto Grid::Config::cell_size() const -> Eigen::Vector3f {
    return _physical_size.cwiseQuotient(_cell_extents.cast<float>());
}

// ------------------------------------------------------------
// flat sizes

auto Grid::Config::size() const -> std::size_t {
    const auto e = extents();
    return std::size_t(e.x()) * e.y() * e.z();
}

auto Grid::Config::size_u() const -> std::size_t {
    const auto e = extents_u();
    return std::size_t(e.x()) * e.y() * e.z();
}

auto Grid::Config::size_v() const -> std::size_t {
    const auto e = extents_v();
    return std::size_t(e.x()) * e.y() * e.z();
}

auto Grid::Config::size_w() const -> std::size_t {
    const auto e = extents_w();
    return std::size_t(e.x()) * e.y() * e.z();
}

// ============================================================
// Grid implementation

Grid::Grid(Config grid_config,
           const SimulationSettings::PhysicsSettings& physics)
    : _config(grid_config) {
    resize(grid_config, physics.reference_temperature,
           physics.reference_viscosity);
}

void Grid::resize(Config cfg,
                  const SimulationSettings::PhysicsSettings& physics) {
    resize(cfg, physics.reference_temperature, physics.reference_viscosity);
}
void Grid::resize(Config cfg, float initial_temp, float initial_eta) {
    _config = cfg;

    u.setZero(static_cast<Eigen::Index>(cfg.size_u()));
    v.setZero(static_cast<Eigen::Index>(cfg.size_v()));
    w.setZero(static_cast<Eigen::Index>(cfg.size_w()));

    const auto n = static_cast<Eigen::Index>(cfg.size());

    p.setZero(n);
    t.setConstant(n, initial_temp);
    eta.setConstant(n, initial_eta);
    cell_state.setConstant(n, std::to_underlying(CellState::AIR));
}

// ============================================================
// Grid Helpers

// ------------------------------------------------------------
// geometry checks
auto Grid::contains_point(const Eigen::Vector3f& point) const -> bool {
    const auto min = config().min_corner();
    const Eigen::Vector3f max = config().max_corner();

    return (point.array() >= min.array()).all() &&
           (point.array() <= max.array()).all();
}

auto Grid::index_of(const Eigen::Vector3f& point) const -> std::size_t {
    assert(contains_point(point));
    if (!contains_point(point)) {
        throw core::Error("point ({}, {}, {}) is not included in the grid!",
                          point.x(), point.y(), point.z());
    }

    const auto& cfg = config();

    const Eigen::Vector3f local =
        (point - cfg.min_corner()).cwiseQuotient(cfg.cell_size());

    const Eigen::Vector3i ijk =
        local.array().floor().cast<int>().matrix().cwiseMax(0).cwiseMin(
            (cfg.extents() - Eigen::Vector3i::Ones()));

    return cfg.cell(ijk.x(), ijk.y(), ijk.z());
}

// The scalar grid has no ghost cells. All velocity indices above are STORAGE
// indices: physical face (i,j,k) is stored at (i+1,j+1,k+1).
// Domain walls are faces, rather than an extra ring of solid scalar cells.
void enforce_velocity_boundaries(Grid& grid) {
    const auto gc = grid.config();
    const Eigen::Vector3i n = gc.extents();

    // enforce boundary 0 boundary conditions across the domain walls
    for (int k = 0; k < n.z(); ++k) {
        for (int j = 0; j < n.y(); ++j) {
            for (int i = 0; i <= n.x(); ++i) {
                if (boundary::face_state(grid, 0, i + 1, j + 1, k + 1) ==
                    CellState::SOLID) {
                    grid.u[gc.u(i + 1, j + 1, k + 1)] = 0;
                }
            }
        }
    }
    for (int k = 0; k < n.z(); ++k) {
        for (int j = 0; j <= n.y(); ++j) {
            for (int i = 0; i < n.x(); ++i) {
                if (boundary::face_state(grid, 1, i + 1, j + 1, k + 1) ==
                    CellState::SOLID) {
                    grid.v[gc.v(i + 1, j + 1, k + 1)] = 0;
                }
            }
        }
    }
    for (int k = 0; k <= n.z(); ++k) {
        for (int j = 0; j < n.y(); ++j) {
            for (int i = 0; i < n.x(); ++i) {
                if (boundary::face_state(grid, 2, i + 1, j + 1, k + 1) ==
                    CellState::SOLID) {
                    grid.w[gc.w(i + 1, j + 1, k + 1)] = 0;
                }
            }
        }
    }

    // Free-slip exterior ghosts: extend tangential velocities constantly;
    // reflect normal velocities about their zero wall face.
    const auto fill = [&](auto& field, Eigen::Vector3i ex, const auto& row,
                          int axis) {
        for (int k = 0; k < ex.z(); ++k) {
            for (int j = 0; j < ex.y(); ++j) {
                for (int i = 0; i < ex.x(); ++i) {
                    Eigen::Vector3i q{i, j, k};

                    // make sure index is in bounds
                    if ((q.array() > 0).all() &&
                        (q.array() < ex.array() - 1).all()) {
                        continue;
                    }

                    Eigen::Vector3i src = q.cwiseMax(1).cwiseMin(
                        ex - Eigen::Vector3i::Constant(2));

                    auto sign = 1.f;

                    if (q[axis] == 0) {
                        src[axis] = 2;
                        sign = -1;
                    }
                    if (q[axis] == ex[axis] - 1) {
                        src[axis] = ex[axis] - 3;
                        sign = -1;
                    }
                    field[row(i, j, k)] =
                        sign * field[row(src.x(), src.y(), src.z())];
                }
            }
        }
    };

    fill(
        grid.u, gc.extents_u(),
        [&](int i, int j, int k) { return gc.u(i, j, k); }, 0);
    fill(
        grid.v, gc.extents_v(),
        [&](int i, int j, int k) { return gc.v(i, j, k); }, 1);
    fill(
        grid.w, gc.extents_w(),
        [&](int i, int j, int k) { return gc.w(i, j, k); }, 2);
}

void classify_cells_from_markers(Grid& grid, const Eigen::MatrixXf& markers) {
    const auto& gc = grid.config();
    const auto ex = gc.extents();

    for (Eigen::Index r = 0; r < grid.cell_state.size(); ++r) {
        if (grid.cell_state[r] != CellState::SOLID) {
            grid.cell_state[r] = std::to_underlying(CellState::AIR);
        }
    }

    for (Eigen::Index r = 0; r < markers.rows(); ++r) {
        const Eigen::Vector3f point = markers.row(r).transpose();
        if (!point.allFinite() || !grid.contains_point(point)) {
            continue;
        }
        auto& state = grid.cell_state[grid.index_of(point)];
        if (state != CellState::SOLID) {
            state = std::to_underlying(CellState::FULL);
        }
    }

    const std::array<Eigen::Vector3i, 6> offsets{
        {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}},
    };

    // Out-of-domain neighbours are wall faces, not air or solid scalar cells.
    for (int k = 0; k < ex.z(); ++k) {
        for (int j = 0; j < ex.y(); ++j) {
            for (int i = 0; i < ex.x(); ++i) {
                auto& state = grid.cell_state[gc.cell(i, j, k)];
                if (state != CellState::FULL) continue;

                for (const auto& offset : offsets) {
                    const Eigen::Vector3i q = Eigen::Vector3i(i, j, k) + offset;
                    if (boundary::cell_state(grid, q.x(), q.y(), q.z()) ==
                        CellState::AIR) {
                        state = std::to_underlying(CellState::SURFACE);
                        break;
                    }
                }
            }
        }
    }
}
