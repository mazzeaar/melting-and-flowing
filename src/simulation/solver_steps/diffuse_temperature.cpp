#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>

#include "../boundary_conditions.hpp"
#include "../solver.hpp"

// Step 6: Temperature diffusion
// T_new - dt * kappa * ∇²T_new = T1
void Solver::diffuse_temperature(Config cfg) {
    using float_t = Solver::float_type;

    auto& grid = cfg.grid;
    const auto gc = grid.config();

    const auto ex = gc.extents();
    const auto h = gc.cell_size();

    const int nx = ex.x();
    const int ny = ex.y();
    const int nz = ex.z();

    const auto dt = cfg.settings.dt;
    const auto thermal_diffusivity = cfg.physics.diffusivity;

    const float_t ax = dt * thermal_diffusivity / (h.x() * h.x());
    const float_t ay = dt * thermal_diffusivity / (h.y() * h.y());
    const float_t az = dt * thermal_diffusivity / (h.z() * h.z());

    auto& rhs = buff_mat_cell2;
    rhs = grid.t;
    const float_t environment = cfg.physics.environment_temperature;
    temperature_triplets.clear();

    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const auto r = gc.cell(i, j, k);

                const auto state = boundary::cell_state(grid, i, j, k);
                if (state == CellState::AIR) {
                    // Prescribed air temperature; eliminate its column from
                    // liquid rows below to keep the matrix symmetric.
                    rhs[r] = environment;
                    temperature_triplets.emplace_back(r, r, 1.f);
                    continue;
                }

                // Solid walls retain their temperature and insulate the fluid.
                if (state == CellState::SOLID) {
                    temperature_triplets.emplace_back(r, r, 1.f);
                    continue;
                }

                float_t diag = 1.0;

                const auto neighbour = [&](int ni, int nj, int nk, float_t a) {
                    const auto neighbour_state =
                        boundary::cell_state(grid, ni, nj, nk);
                    if (neighbour_state == CellState::SOLID) return;

                    diag += a;
                    if (neighbour_state == CellState::AIR) {
                        rhs[r] += a * environment;
                    } else {
                        temperature_triplets.emplace_back(
                            r, gc.cell(ni, nj, nk), -a);
                    }
                };

                // X neighbours
                if (i > 0) {
                    neighbour(i - 1, j, k, ax);
                }
                if (i + 1 < nx) {
                    neighbour(i + 1, j, k, ax);
                }

                // Y neighbours
                if (j > 0) {
                    neighbour(i, j - 1, k, ay);
                }
                if (j + 1 < ny) {
                    neighbour(i, j + 1, k, ay);
                }

                // Z neighbours
                if (k > 0) {
                    neighbour(i, j, k - 1, az);
                }
                if (k + 1 < nz) {
                    neighbour(i, j, k + 1, az);
                }

                temperature_triplets.emplace_back(r, r, diag);
            }
        }
    }

    temperature_A.setFromTriplets(temperature_triplets.begin(),
                                  temperature_triplets.end());

    temperature_solver.setMaxIterations(cfg.settings.max_solver_iterations);
    temperature_solver.setTolerance(cfg.settings.solver_tolerance);
    temperature_solver.compute(temperature_A);

    if (temperature_solver.info() != Eigen::Success) {
        throw std::runtime_error("Temperature diffusion setup failed.");
    }

    buff_mat_cell1 = temperature_solver.solve(rhs);
    if (temperature_solver.info() != Eigen::Success) {
        throw std::runtime_error("Temperature diffusion failed.");
    }

    grid.t.swap(buff_mat_cell1);
}
