#include "../solver.hpp"
#include "core/benchmark.hpp"
#include "core/exception.hpp"
#include "core/log.hpp"
#include "simulation/boundary_conditions.hpp"

void Solver::prepare(Solver::Config cfg) {
    Log("[Solver] Preparing solver");
    update_viscosity(cfg);
    enforce_velocity_boundaries(cfg.grid);

    const auto& gconf = cfg.grid.config();

    const auto n = gconf.size();
    const auto nu = gconf.size_u();
    const auto nv = gconf.size_v();
    const auto nw = gconf.size_w();

    {  // new buffers
        // eigen vector buffers
        buff_mat_u1.resize(nu);
        buff_mat_v1.resize(nv);
        buff_mat_w1.resize(nw);
        buff_mat_cell1.resize(n);
        buff_mat_cell2.resize(n);

        buff_mat_u2.resize(nu);
        buff_mat_v2.resize(nv);
        buff_mat_w2.resize(nw);

        // triplet buffers
        trip_u.resize(nu);
        trip_v.resize(nu);
        trip_w.resize(nu);
        trip_cell.resize(n);

        // cell state buffer
        buff_mat_cell_state.resize(n);
    }

    {  // each staggered component has its own number of unknowns
        viscosity_A_u.resize(nu, nu);
        viscosity_A_v.resize(nv, nv);
        viscosity_A_w.resize(nw, nw);
    }

    {  // temperature advection buffer
        temperature_triplets.reserve(7 * n);
        temperature_A.resize(n, n);
    }
}

auto cfl_dt(const Grid& grid, float cfl) -> float {
    const auto& gc = grid.config();
    const auto ex = gc.extents();
    const auto h = gc.cell_size();

    float max_rate = 0.0f;

    for (int k = 0; k < ex.z(); ++k) {
        for (int j = 0; j < ex.y(); ++j) {
            for (int i = 0; i < ex.x(); ++i) {
                const auto state = grid.cell_state[gc.cell(i, j, k)];
                if (not boundary::is_liquid(state)) {
                    continue;
                }

                // Both faces bounding this liquid cell; +1 for velocity ghosts.
                const float u =
                    std::max(std::abs(grid.u[gc.u(i + 1, j + 1, k + 1)]),
                             std::abs(grid.u[gc.u(i + 2, j + 1, k + 1)]));

                const float v =
                    std::max(std::abs(grid.v[gc.v(i + 1, j + 1, k + 1)]),
                             std::abs(grid.v[gc.v(i + 1, j + 2, k + 1)]));

                const float w =
                    std::max(std::abs(grid.w[gc.w(i + 1, j + 1, k + 1)]),
                             std::abs(grid.w[gc.w(i + 1, j + 1, k + 2)]));

                max_rate =
                    std::max(max_rate, u / h.x() + v / h.y() + w / h.z());
            }
        }
    }

    return max_rate > 0.0f ? cfl / max_rate
                           : std::numeric_limits<float>::infinity();
}

// one full timestep
// solves for du/dt

void Solver::step(Solver::Config cfg) {
    benchmark.tick("total");

    if (!std::isfinite(cfg.settings.dt) || cfg.settings.dt <= 0) {
        throw core::Error("Invalid timestep");
    }

    update_viscosity(cfg);
    single_step(cfg);

    benchmark.tock("total");
}

template <typename F>
auto cfl_substep(Solver::Config cfg, F&& func) -> std::size_t {
    auto remaining = cfg.settings.dt;
    std::size_t substeps = 0;

    while (remaining > 0.0f) {
        if (substeps >= cfg.settings.max_substeps) {
            throw core::Error("CFL substep limit reached");
        }

        const auto dt = std::min(remaining, cfl_dt(cfg.grid, cfg.settings.cfl));

        if (!std::isfinite(dt) || dt <= 0.0f || remaining - dt == remaining) {
            throw core::Error("Invalid CFL timestep");
        }

        cfg.settings.dt = dt;
        func(cfg);

        remaining -= dt;
        ++substeps;
    }

    return substeps;
}

void Solver::single_step(Solver::Config cfg) {
    benchmark.tick_cfl("advect_velocity");
    cfl_substep(cfg, [&](auto subcfg) {
        advect_velocity(subcfg);
        enforce_velocity_boundaries(subcfg.grid);
    });
    benchmark.tock_cfl("advect_velocity");

    benchmark.tick_cfl("diffuse_velocity");
    diffuse_velocity(cfg);
    enforce_velocity_boundaries(cfg.grid);
    benchmark.tock_cfl("diffuse_velocity");

    benchmark.tick_cfl("solve_pressure");
    solve_pressure(cfg);
    benchmark.tock_cfl("solve_pressure");

    benchmark.tick_cfl("project_velocity");
    project_velocity(cfg);
    enforce_velocity_boundaries(cfg.grid);
    benchmark.tock_cfl("project_velocity");

    benchmark.tick_cfl("extrapolate_velocity");
    extrapolate_velocity(cfg);
    enforce_velocity_boundaries(cfg.grid);
    benchmark.tock_cfl("extrapolate_velocity");

    benchmark.tick_cfl("advect_temperature");
    cfl_substep(cfg, [&](auto subcfg) { advect_temperature(subcfg); });
    benchmark.tock_cfl("advect_temperature");

    benchmark.tick_cfl("diffuse_temperature");
    diffuse_temperature(cfg);
    benchmark.tock_cfl("diffuse_temperature");

    benchmark.tick_cfl("update_viscosity");
    update_viscosity(cfg);
    benchmark.tock_cfl("update_viscosity");

    benchmark.tick_cfl("advect_particles");
    const auto substeps =
        cfl_substep(cfg, [&](auto subcfg) { advect_particles(subcfg); });
    benchmark.tock_cfl("advect_particles");

    benchmark.tick_cfl("classify_cells");
    classify_cells_from_markers(cfg.grid, cfg.particles);
    boundary::apply_environment_temperature(
        cfg.grid, cfg.physics.environment_temperature);
    enforce_velocity_boundaries(cfg.grid);
    benchmark.tock_cfl("classify_cells");

    benchmark.tick_cfl("extrapolate_velocity_2");
    extrapolate_velocity(cfg);
    enforce_velocity_boundaries(cfg.grid);
    benchmark.tock_cfl("extrapolate_velocity_2");

    benchmark.end_step(substeps);
}
