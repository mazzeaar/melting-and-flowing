#include "particles.hpp"

#include "core/log.hpp"

Particles::Particles(const Grid& grid, const Mesh& mesh) {
    const auto& gc = grid.config();
    const auto ex = gc.extents();
    const auto h = gc.cell_size();
    Eigen::MatrixXf candidates(8 * gc.size(), 3);
    Eigen::Index count = 0;

    for (int k = 0; k < ex.z(); ++k) {
        for (int j = 0; j < ex.y(); ++j) {
            for (int i = 0; i < ex.x(); ++i) {
                if (grid.cell_state[gc.cell(i, j, k)] == CellState::SOLID) {
                    continue;
                }
                // Regular 2x2x2 samples at 1/4 and 3/4 along each cell axis.
                for (int z = 0; z < 2; ++z) {
                    for (int y = 0; y < 2; ++y) {
                        for (int x = 0; x < 2; ++x) {
                            const Eigen::Vector3f local(i + 0.25f + 0.5f * x,
                                                        j + 0.25f + 0.5f * y,
                                                        k + 0.25f + 0.5f * z);
                            candidates.row(count++) =
                                (gc.min_corner() + local.cwiseProduct(h))
                                    .transpose();
                        }
                    }
                }
            }
        }
    }
    candidates.conservativeResize(count, Eigen::NoChange);

    const auto inside = mesh.contains_many(candidates);
    positions.resize(inside.count(), 3);
    Eigen::Index row = 0;
    for (Eigen::Index r = 0; r < candidates.rows(); ++r) {
        if (inside[r]) positions.row(row++) = candidates.row(r);
    }
    if (positions.rows() == 0) {
        throw core::Error("No liquid markers inside mesh; increase base grid "
                          "resolution");
    }

    Log("Generated {} liquid volume markers", positions.rows());
}
