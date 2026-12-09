#include <array>
#include <cmath>
#include <vector>

#include "../boundary_conditions.hpp"
#include "../solver.hpp"

// Velocity extrapolation into the air.
// Implementation according to "Fluid Flow for the Rest of Us: Tutorial of the
// Marker and Cell Method in Computer Graphics"
void Solver::extrapolate_velocity(Config cfg) {
    auto& grid = cfg.grid;
    const auto& gc = grid.config();

    const int layers = static_cast<int>(std::ceil(cfg.settings.cfl)) + 2;

    constexpr int unknown = -1;

    const std::array<Eigen::Vector3i, 6> offsets{
        {{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}},
    };

    const auto for_each_face = [](Eigen::Vector3i extents, auto&& func) {
        for (int k = 1; k < extents.z() - 1; ++k) {
            for (int j = 1; j < extents.y() - 1; ++j) {
                for (int i = 1; i < extents.x() - 1; ++i) {
                    func(i, j, k);
                }
            }
        }
    };

    const auto extrapolate_component = [&](Eigen::VectorXf& field,
                                           Eigen::Vector3i extents, int axis,
                                           auto&& index) {
        // layer of each face, `unknown` if it has no valid velocity yet
        std::vector<int> layer(static_cast<std::size_t>(field.size()), unknown);

        const auto is_air = [&](int i, int j, int k) {
            return boundary::face_state(grid, axis, i, j, k) == CellState::AIR;
        };

        // Layer 0 initialization
        for_each_face(extents, [&](int i, int j, int k) {
            if (boundary::face_state(grid, axis, i, j, k) == CellState::FULL) {
                layer[index(i, j, k)] = 0;
            }
        });

        // Propagate outwards
        for (int current = 1; current <= layers; ++current) {
            for_each_face(extents, [&](int i, int j, int k) {
                const auto idx = index(i, j, k);

                if (layer[idx] != unknown || !is_air(i, j, k)) {
                    return;
                }

                float sum = 0.0f;
                int count = 0;

                for (const auto& o : offsets) {
                    const auto n = index(i + o.x(), j + o.y(), k + o.z());

                    // Only neighbours from earlier layers count
                    if (layer[n] != unknown && layer[n] < current) {
                        sum += field[n];
                        ++count;
                    }
                }

                if (count > 0) {
                    field[idx] = sum / static_cast<float>(count);
                    layer[idx] = current;
                }
            });
        }

        // Drop any velocity for air faces out of reach
        for_each_face(extents, [&](int i, int j, int k) {
            const auto idx = index(i, j, k);

            if (layer[idx] == unknown && is_air(i, j, k)) {
                field[idx] = 0.0f;
            }
        });
    };

    extrapolate_component(grid.u, gc.extents_u(), 0,
                          [&](int i, int j, int k) { return gc.u(i, j, k); });
    extrapolate_component(grid.v, gc.extents_v(), 1,
                          [&](int i, int j, int k) { return gc.v(i, j, k); });
    extrapolate_component(grid.w, gc.extents_w(), 2,
                          [&](int i, int j, int k) { return gc.w(i, j, k); });
}
