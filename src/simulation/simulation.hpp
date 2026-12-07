#pragma once

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <memory>

#include "boundary_conditions.hpp"
#include "core/exception.hpp"
#include "core/paths.hpp"
#include "grid.hpp"
#include "particles.hpp"
#include "settings.hpp"
#include "solver.hpp"

struct Simulation {
    SimulationSettings settings;
    Grid grid;
    Particles particles;
    Solver solver;

    static constexpr auto default_mesh = "bunny.obj";
    std::filesystem::path mesh_path = core::paths::mesh(default_mesh);
    std::size_t step_count = 0;
    double time = 0.0;

    Simulation(SimulationSettings settings)
        : settings{settings}, grid{settings.grid, settings.physics} {}

    Simulation(const Simulation&) = delete;
    Simulation& operator=(const Simulation&) = delete;
    Simulation(Simulation&&) = delete;
    Simulation& operator=(Simulation&&) = delete;

    auto write_mesh(Mesh& mesh) { Log("TODO: implement grid to mesh"); }

    auto load_mesh(const std::unique_ptr<Mesh>& mesh) {
        if (!mesh) {
            throw core::Error("Simulation::load_mesh(): mesh is nullptr :(");
        }

        const Grid::Config base_config{settings.grid};
        const float h = settings.grid.cell_size;
        // Fit once to the base domain with one cell of side/top clearance.
        // Padding changes the domain, never the model scale or cell size.
        mesh->fit_to_box(base_config.min_corner() + Eigen::Vector3f(h, 0, h),
                         base_config.max_corner() - Eigen::Vector3f::Constant(h));
        const int extra =
            std::max(1, settings.initialization.domain_padding_cells) - 1;
        auto domain = settings.grid;
        domain.origin -= h * Eigen::Vector3f(extra, 0, extra);
        domain.cell_counts += Eigen::Vector3i(2 * extra, extra, 2 * extra);
        const Grid::Config grid_config{domain};

        // Reset all fields as well as particles, using the current settings.
        grid.resize(grid_config, settings.initialization.initial_temperature,
                    settings.physics.reference_viscosity);

        particles = Particles(grid, *mesh);
        mesh_path = mesh->file_path;

        time = 0.0;
        step_count = 0;

        classify_cells_from_markers(grid, particles.positions);
        boundary::apply_environment_temperature(
            grid, settings.physics.environment_temperature);
        enforce_velocity_boundaries(grid);

        solver.prepare(Solver::Config{
            .grid = grid,
            .particles = particles.positions,
            .settings = settings.solver,
            .physics = settings.physics,
        });
    }

    void step(double dt) {
        if (settings.solver.max_steps != 0 &&
            step_count >= settings.solver.max_steps) {
            return;
        }
        settings.solver.dt = dt;

        solver.step(Solver::Config{
            .grid = grid,
            .particles = particles.positions,
            .settings = settings.solver,
            .physics = settings.physics,
        });

        time += dt;
        ++step_count;
    }
};
