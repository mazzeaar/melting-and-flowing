#include "visualizer.hpp"

#include <imgui.h>
#include <polyscope/point_cloud.h>
#include <polyscope/polyscope.h>
#include <polyscope/view.h>
#include <polyscope/volume_grid.h>

#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <exception>
#include <filesystem>
#include <format>
#include <limits>
#include <memory>
#include <utility>
#include <vector>

#include "core/exception.hpp"
#include "glm/ext/vector_float2.hpp"
#include "material_presets.hpp"
#include "polyscope/messages.h"
#include "polyscope/options.h"
#include "polyscope/pick.h"
#include "polyscope/surface_mesh.h"
#include "simulation/grid.hpp"
#include "simulation/simulation.hpp"

namespace visualization {

namespace {

enum class BrushMode { Increase, Decrease, Stabilize };

void apply_temperature_brush(Grid& grid, const Eigen::Vector3f& center,
                             float radius, float amount, BrushMode mode,
                             float base_temperature) {
    const auto& cfg = grid.config();
    const Eigen::Vector3f min = cfg.min_corner();
    const Eigen::Vector3f h = cfg.cell_size();
    const Eigen::Vector3i last = cfg.extents() - Eigen::Vector3i::Ones();

    const auto to_cell = [&](const Eigen::Vector3f& p) -> Eigen::Vector3i {
        return (p - min).cwiseQuotient(h).array().floor().cast<int>().matrix();
    };

    const Eigen::Vector3f r = Eigen::Vector3f::Constant(radius);
    const Eigen::Vector3i lo = to_cell(center - r).cwiseMax(0);
    const Eigen::Vector3i hi = to_cell(center + r).cwiseMin(last);
    const Eigen::Vector3i center_cell = to_cell(center);

    const float sigma = radius / 3.0f;
    const float inv_two_sigma_sq = 1.0f / (2.0f * sigma * sigma);
    const float radius_sq = radius * radius;

    for (int k = lo.z(); k <= hi.z(); ++k) {
        for (int j = lo.y(); j <= hi.y(); ++j) {
            for (int i = lo.x(); i <= hi.x(); ++i) {
                const Eigen::Vector3i ijk(i, j, k);
                const Eigen::Vector3f cell_center =
                    min + (ijk.cast<float>() + Eigen::Vector3f::Constant(0.5f))
                              .cwiseProduct(h);
                const float d2 = (cell_center - center).squaredNorm();
                if (d2 > radius_sq && ijk != center_cell) continue;

                const float delta = amount * std::exp(-d2 * inv_two_sigma_sq);
                const auto cell = cfg.cell(i, j, k);
                if (!boundary::is_liquid(grid.cell_state[cell])) continue;
                float& t = grid.t[cell];
                switch (mode) {
                case BrushMode::Increase: t += delta; break;
                case BrushMode::Decrease: t = std::max(0.0f, t - delta); break;
                case BrushMode::Stabilize:
                    t += std::clamp(base_temperature - t, -delta, delta);
                    break;
                }
            }
        }
    }
}

// Value of the cell containing each point (points outside are clamped).
auto sample_cells(const Grid::Config& cfg, const auto& values,
                  const Eigen::MatrixXf& points) -> std::vector<float> {
    const Eigen::Vector3f min = cfg.min_corner();
    const Eigen::Vector3f h = cfg.cell_size();
    const Eigen::Vector3i last = cfg.extents() - Eigen::Vector3i::Ones();

    std::vector<float> out(static_cast<std::size_t>(points.rows()));
    for (Eigen::Index p = 0; p < points.rows(); ++p) {
        const Eigen::Vector3f point = points.row(p).transpose();
        const Eigen::Vector3i ijk = (point - min)
                                        .cwiseQuotient(h)
                                        .array()
                                        .floor()
                                        .cast<int>()
                                        .matrix()
                                        .cwiseMax(0)
                                        .cwiseMin(last);
        out[static_cast<std::size_t>(p)] =
            values[cfg.cell(ijk.x(), ijk.y(), ijk.z())];
    }
    return out;
}

// Trilinear interpolation between the centers of liquid cells only. The
// reconstructed surface sits at the liquid/air boundary, and air cells hold the
// room temperature, which would tint the whole surface.
auto sample_liquid_cells(const Grid::Config& cfg, const Eigen::VectorXf& values,
                         const Eigen::VectorXi& state,
                         const Eigen::MatrixXf& points) -> std::vector<float> {
    const Eigen::Vector3f min = cfg.min_corner();
    const Eigen::Vector3f h = cfg.cell_size();
    const Eigen::Vector3i ext = cfg.extents();
    const auto inside = [&](const Eigen::Vector3i& c) {
        return (c.array() >= 0).all() && (c.array() < ext.array()).all();
    };

    std::vector<float> out(static_cast<std::size_t>(points.rows()));
    for (Eigen::Index p = 0; p < points.rows(); ++p) {
        const Eigen::Vector3f point = points.row(p).transpose();
        // Continuous index relative to cell centers.
        const Eigen::Vector3f x =
            (point - min).cwiseQuotient(h) - Eigen::Vector3f::Constant(0.5f);
        const Eigen::Vector3i base = x.array().floor().cast<int>().matrix();
        const Eigen::Vector3f f = x - base.cast<float>();

        float sum = 0.f;
        float weight = 0.f;
        for (int dz = 0; dz < 2; ++dz) {
            for (int dy = 0; dy < 2; ++dy) {
                for (int dx = 0; dx < 2; ++dx) {
                    const Eigen::Vector3i c = base + Eigen::Vector3i(dx, dy, dz);
                    if (!inside(c)) continue;
                    const auto cell = cfg.cell(c.x(), c.y(), c.z());
                    if (!boundary::is_liquid(state[cell])) continue;
                    const float w = (dx ? f.x() : 1.f - f.x()) *
                                    (dy ? f.y() : 1.f - f.y()) *
                                    (dz ? f.z() : 1.f - f.z());
                    sum += w * values[cell];
                    weight += w;
                }
            }
        }

        // No liquid in the stencil: average the liquid neighbours of the
        // containing cell, else fall back to the containing cell itself.
        if (weight <= 1e-6f) {
            const Eigen::Vector3i own = (point - min)
                                            .cwiseQuotient(h)
                                            .array()
                                            .floor()
                                            .cast<int>()
                                            .matrix()
                                            .cwiseMax(0)
                                            .cwiseMin(ext - Eigen::Vector3i::Ones());
            sum = 0.f;
            weight = 0.f;
            for (int dz = -1; dz <= 1; ++dz) {
                for (int dy = -1; dy <= 1; ++dy) {
                    for (int dx = -1; dx <= 1; ++dx) {
                        const Eigen::Vector3i c = own + Eigen::Vector3i(dx, dy, dz);
                        if (!inside(c)) continue;
                        const auto cell = cfg.cell(c.x(), c.y(), c.z());
                        if (!boundary::is_liquid(state[cell])) continue;
                        sum += values[cell];
                        weight += 1.f;
                    }
                }
            }
            if (weight == 0.f) {
                sum = values[cfg.cell(own.x(), own.y(), own.z())];
                weight = 1.f;
            }
        }
        out[static_cast<std::size_t>(p)] = sum / weight;
    }
    return out;
}

// updateData() keeps the old color range, so it is set explicitly from the
// current data. Widened to at least 1 K so a uniform field still maps cleanly.
auto temperature_range(const Eigen::VectorXf& temperature)
    -> std::pair<double, double> {
    if (temperature.size() == 0) return {0.0, 1.0};
    const double lo = temperature.minCoeff();
    const double hi = temperature.maxCoeff();
    return {lo, std::max(hi, lo + 1.0)};
}

// Hides the preview before picking, otherwise the pick hits the brush sphere.
auto pick_scene_under_mouse() -> polyscope::PickResult {
    if (polyscope::hasPointCloud("Brush")) {
        polyscope::getPointCloud("Brush")->setEnabled(false);
    }
    const auto mouse_pos = ImGui::GetMousePos();
    return polyscope::pickAtScreenCoords(glm::vec2(mouse_pos.x, mouse_pos.y));
}

// Simple View tints the "approach" brush by how hot it is relative to the room:
// warmer is red, colder is blue, equal is grey.
auto brush_color(BrushMode mode, bool simple, float brush_kelvin,
                 float room_kelvin) -> glm::vec3 {
    const glm::vec3 hot{0.9f, 0.25f, 0.15f};
    const glm::vec3 cold{0.2f, 0.45f, 0.95f};
    const glm::vec3 neutral{0.7f, 0.7f, 0.7f};
    switch (mode) {
    case BrushMode::Increase: return hot;
    case BrushMode::Decrease: return cold;
    case BrushMode::Stabilize: break;
    }
    if (!simple) return neutral;
    const float x = std::clamp((brush_kelvin - room_kelvin) / 50.f, -1.f, 1.f);
    return x >= 0.f ? neutral + x * (hot - neutral)
                    : neutral - x * (cold - neutral);
}

void update_brush_preview(bool visible, const polyscope::PickResult& hit,
                          float radius, glm::vec3 color) {
    if (!visible || !hit.isHit) {
        if (polyscope::hasPointCloud("Brush")) {
            polyscope::getPointCloud("Brush")->setEnabled(false);
        }
        return;
    }

    const std::vector<glm::vec3> center{hit.position};
    auto* brush = polyscope::hasPointCloud("Brush")
                      ? polyscope::getPointCloud("Brush")
                      : polyscope::registerPointCloud("Brush", center);
    brush->updatePointPositions(center);
    brush->setPointRadius(radius, false);
    brush->setPointColor(color);
    brush->setTransparency(0.35f);
    brush->setEnabled(true);
}

}  // namespace

template <typename F> void handle_errors(F&& fn) {
    try {
        std::forward<F>(fn)();
    } catch (const core::Error& e) {
        polyscope::warning("Error", e.what());
    } catch (const std::exception& e) {
        polyscope::error(std::format("Unexpected error: {}", e.what()));
    } catch (...) {
        polyscope::error("Unknown exception");
    }
}

Visualizer::Visualizer(Simulation& sim)
    : settings_{sim.settings}, mesh_path_{sim.mesh_path}, simulation_{sim} {}

Visualizer::~Visualizer() {
    polyscope::state::filesDroppedCallback = nullptr;
    polyscope::state::userCallback = nullptr;
}

void Visualizer::init() {
    polyscope::options::giveFocusOnShow = true;
    polyscope::init();

    scene_defaults_ = {
        .background = polyscope::view::bgColor,
        .ground_mode = polyscope::options::groundPlaneMode,
        .ground_height_mode = polyscope::options::groundPlaneHeightMode,
        .ground_height = polyscope::options::groundPlaneHeight,
        .shadow_darkness = polyscope::options::shadowDarkness,
    };
    if (view_mode_ == ViewMode::Simple) apply_preset(preset_);
    apply_view_style();

    load_mesh(mesh_path_);

    polyscope::state::userCallback = [this] {
        handle_errors([this] {
            try {
                callback();
            } catch (...) {
                running_ = false;
                simulation_.set_running(false);
                throw;
            }
        });
    };

    polyscope::state::filesDroppedCallback = [this](auto files) {
        handle_errors([this, &files] {
            for (std::filesystem::path file : files) {
                load_mesh(file);
            }
        });
    };
}

void Visualizer::run() {
    init();
    polyscope::show();
}

void Visualizer::load_mesh(std::filesystem::path file) {
    if (file.extension() != ".obj") {
        throw core::Error(
            "Invalid file '{}', only *.obj is supported as of now",
            file.extension().string());
    }

    mesh_path_ = std::move(file);
    reset();
}

void Visualizer::callback() {
    // The mode at frame start decides the UI; polyscope already opened (or
    // skipped) its user window for it, so a switch only applies next frame.
    const ViewMode mode = view_mode_;

    // Poll only: these calls never wait for a timestep or mesh to finish.
    update();
    draw_mode_switch();
    if (mode == ViewMode::Simple) {
        draw_simple_controls();
    } else {
        draw_controls();
        grid_stats_.draw(simulation_);
    }

    if (view_mode_ != mode) apply_view_style();
}

void Visualizer::draw_advanced_settings(bool& settings_changed, bool& mesh_changed,
                                       std::optional<float>& temperature_edit) {
    auto& grid = settings_.grid;
    auto& solver = settings_.solver;
    auto& physics = settings_.physics;
    auto& init = settings_.initialization;

    // Grid
    if (ImGui::CollapsingHeader("Grid")) {
        ImGui::TextDisabled("Changes require reset");

        settings_changed |= ImGui::InputFloat3("Origin", grid.origin.data());

        settings_changed |=
            ImGui::InputInt3("Base cell counts", grid.cell_counts.data());

        settings_changed |= ImGui::InputFloat("Cell size (m)", &grid.cell_size,
                                              0.001f, 0.01f, "%.6g");

        grid.cell_counts =
            grid.cell_counts.cwiseMax(Eigen::Vector3i(3, 2, 3));
        grid.cell_size = std::max(grid.cell_size, 1e-6f);
    }

    // Solver
    if (ImGui::CollapsingHeader("Solver", ImGuiTreeNodeFlags_DefaultOpen)) {
        settings_changed |=
            ImGui::InputFloat("dt (s)", &solver.dt, 0.0001f, 0.001f, "%.6g");

        settings_changed |= ImGui::SliderFloat("CFL", &solver.cfl, 0.01f, 1.0f);

        int max_substeps = static_cast<int>(solver.max_substeps);
        if (ImGui::InputInt("Max substeps", &max_substeps)) {
            settings_changed = true;
            solver.max_substeps =
                static_cast<std::size_t>(std::max(1, max_substeps));
        }

        int max_steps = static_cast<int>(solver.max_steps);
        if (ImGui::InputInt("Max steps (0 = unlimited)", &max_steps)) {
            settings_changed = true;
            solver.max_steps = static_cast<std::size_t>(std::max(0, max_steps));
        }

        ImGui::SeparatorText("Diffusion solvers");

        settings_changed |=
            ImGui::InputInt("Max iterations", &solver.max_solver_iterations);

        settings_changed |= ImGui::InputFloat(
            "Tolerance", &solver.solver_tolerance, 1e-7f, 1e-6f, "%.3e");
    }

    // Mesh reconstruction
    if (ImGui::CollapsingHeader("Mesh reconstructure")) {
        mesh_changed |=
            ImGui::InputInt("Resolution upfactor", &resolution_upfactor);
        resolution_upfactor = std::max(1, resolution_upfactor);

        mesh_changed |=
            ImGui::InputFloat("Particle radius factor", &radius_factor);
        radius_factor = std::max(0.01f, radius_factor);

        mesh_changed |=
            ImGui::SliderInt("Marker stride", &marker_stride, 1, 32);
        marker_stride = std::max(marker_stride, 1);
        ImGui::TextDisabled("Use every n-th marker for the surface");
    }

    // Physics
    if (ImGui::CollapsingHeader("Physics", ImGuiTreeNodeFlags_DefaultOpen)) {
        settings_changed |=
            ImGui::InputFloat("Gravity (m/s^2)", &physics.gravity, 0.1f, 1.0f);

        settings_changed |= ImGui::InputFloat("Density (kg/m^3)",
                                              &physics.density, 10.0f, 100.0f);

        settings_changed |= ImGui::SliderFloat(
            "Thermal diffusivity (m^2/s)", &physics.diffusivity, 1e-9f, 1e-3f,
            "%.3e", ImGuiSliderFlags_Logarithmic);

        float temperature = init.initial_temperature;
        if (ImGui::InputFloat("Set material temperature (K)", &temperature,
                              1.0f, 10.0f, "%.2f")) {
            init.initial_temperature = std::max(temperature, 0.0f);
            temperature_edit = init.initial_temperature;
            settings_changed = true;
        }
        ImGui::TextDisabled("Air stays at the environment temperature");
        settings_changed |= ImGui::InputFloat(
            "Environment temperature (K)", &physics.environment_temperature);

        if (ImGui::TreeNode("Temperature-dependent viscosity")) {
            settings_changed |= ImGui::InputFloat(
                "Softening / reference temperature (K)",
                &physics.reference_temperature);

            settings_changed |= ImGui::InputFloat(
                "Viscosity at reference temperature (m^2/s)",
                &physics.reference_viscosity, 0.0f, 0.0f, "%.3e");

            settings_changed |= ImGui::SliderFloat("Thermal sensitivity (1/K)",
                                                   &physics.thermal_sensitivity,
                                                   0.0f, 1.0f, "%.4f");

            settings_changed |= ImGui::InputFloat(
                "Min viscosity", &physics.min_viscosity, 0.0f, 0.0f, "%.3e");

            settings_changed |= ImGui::InputFloat(
                "Max viscosity", &physics.max_viscosity, 0.0f, 0.0f, "%.3e");

            ImGui::TextWrapped("Viscosity is calculated from temperature. "
                               "There is no separate initial viscosity.");
            ImGui::TreePop();
        }
    }

    // Initialization
    if (ImGui::CollapsingHeader("Initialization")) {
        ImGui::TextDisabled("Changes require reset");

        ImGui::TextDisabled("Liquid markers: 2 x 2 x 2 samples per cell");
        settings_changed |= ImGui::SliderInt(
            "Domain padding (cells)", &init.domain_padding_cells, 1, 32);
        ImGui::TextDisabled(
            "Extra padding enlarges the domain; model size stays fixed");

        settings_changed |= ImGui::InputFloat("Initial temperature (K)",
                                              &init.initial_temperature);
    }
}

void Visualizer::draw_controls() {
    auto& settings = settings_;
    bool settings_changed = false;
    bool mesh_changed = false;
    std::optional<float> temperature_edit;
    auto& physics = settings.physics;
    auto& init = settings.initialization;

    ImGui::TextUnformatted("Melting and Flowing");
    ImGui::Separator();

    ImGui::Text("File: %s", mesh_path_.filename().string().c_str());
    ImGui::Text("Step: %zu", snapshot_ ? snapshot_->step : 0);
    ImGui::Text("Time: %.6g s", snapshot_ ? snapshot_->time : 0.0);
    if (!snapshot_) ImGui::TextDisabled("Loading...");

    ImGui::Spacing();

    if (ImGui::Button(running_ ? "Pause" : "Play")) {
        running_ = !running_;
        simulation_.set_running(running_);
    }

    ImGui::SameLine();
    if (ImGui::Button("Step")) {
        running_ = false;
        simulation_.step();
    }

    ImGui::SameLine();
    if (ImGui::Button("Reset")) {
        reset();
    }

    ImGui::Separator();

    if (ImGui::BeginTabBar("Settings")) {
        if (ImGui::BeginTabItem("Material")) {
            ImGui::TextWrapped("Start cold, then heat the model with the brush.");
            ImGui::TextDisabled("Temperatures in C");

            float material_c = init.initial_temperature - 273.15f;
            if (ImGui::InputFloat("Material temperature", &material_c, 1.f, 10.f,
                                  "%.1f")) {
                init.initial_temperature = std::max(0.f, material_c + 273.15f);
                settings_changed = true;
            }
            ImGui::TextWrapped("Used on reset. Apply below to change the current model.");
            if (ImGui::Button("Apply temperature to material")) {
                temperature_edit = init.initial_temperature;
            }

            float environment_c = physics.environment_temperature - 273.15f;
            if (ImGui::InputFloat("Environment temperature", &environment_c,
                                  1.f, 10.f, "%.1f")) {
                physics.environment_temperature =
                    std::max(0.f, environment_c + 273.15f);
                settings_changed = true;
            }

            float softening_c = physics.reference_temperature - 273.15f;
            if (ImGui::InputFloat("Softening temperature", &softening_c, 1.f,
                                  10.f, "%.1f")) {
                physics.reference_temperature =
                    std::max(0.f, softening_c + 273.15f);
                settings_changed = true;
            }
            settings_changed |= ImGui::SliderFloat(
                "Viscosity when soft (m^2/s)", &physics.reference_viscosity,
                0.01f, 1000.f, "%.3g", ImGuiSliderFlags_Logarithmic);
            ImGui::TextWrapped("Higher viscosity flows more slowly. This value applies "
                               "at the softening temperature; colder material is stiffer.");
            ImGui::TextWrapped("Cold material is approximated by very high viscosity.");
            ImGui::TextDisabled("Detailed settings are available in Advanced");
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("Advanced")) {
            draw_advanced_settings(settings_changed, mesh_changed, temperature_edit);
            ImGui::EndTabItem();
        }
        ImGui::EndTabBar();
    }

    ImGui::Separator();
    ImGui::Checkbox("Heat brush", &melt_mode_);
    ImGui::TextDisabled("Left drag: heat | Alt: cool | Shift: approach target");
    if (ImGui::CollapsingHeader("Brush settings")) {
        float target_c = base_temperature_kelvin - 273.15f;
        if (ImGui::InputFloat("Shift target (C)", &target_c, 1.f, 10.f, "%.1f")) {
            base_temperature_kelvin = std::max(0.f, target_c + 273.15f);
        }
        ImGui::SliderFloat("Brush radius (m)", &brush_radius_, 0.001f, 1.0f,
                           "%.4f", ImGuiSliderFlags_Logarithmic);
        ImGui::SliderFloat("Brush strength (K/s)", &brush_strength_, 1.0f,
                           10000.0f, "%.1f", ImGuiSliderFlags_Logarithmic);
        brush_radius_ = std::max(brush_radius_, 1e-6f);
        brush_strength_ = std::max(brush_strength_, 0.0f);
    }

    ImGui::Separator();

    if (ImGui::Button("Restore defaults")) {
        settings = SimulationSettings{};
        reset();
    }

    commit_settings(settings_changed, mesh_changed, temperature_edit);

    if (const auto range = material_temperature_c()) {
        ImGui::Text("Current material: %.1f .. %.1f C", range->first,
                    range->second);
    }
}

void Visualizer::commit_settings(bool settings_changed, bool mesh_changed,
                                 std::optional<float> temperature_edit) {
    const auto& settings = settings_;
    auto& solver = settings_.solver;
    auto& physics = settings_.physics;
    auto& init = settings_.initialization;

    // Maintain invariants.
    solver.dt = std::max(solver.dt, 1e-7f);
    solver.cfl = std::max(solver.cfl, 1e-4f);
    solver.max_substeps = std::max<std::size_t>(solver.max_substeps, 1);
    solver.max_solver_iterations = std::max(solver.max_solver_iterations, 1);
    solver.solver_tolerance = std::max(solver.solver_tolerance, 1e-12f);

    physics.environment_temperature =
        std::max(physics.environment_temperature, 0.f);
    physics.reference_temperature = std::max(physics.reference_temperature, 0.f);
    physics.thermal_sensitivity = std::max(physics.thermal_sensitivity, 0.f);
    physics.density = std::max(physics.density, 1e-6f);
    physics.diffusivity = std::max(physics.diffusivity, 0.0f);
    physics.reference_viscosity = std::max(physics.reference_viscosity, 1e-12f);
    physics.min_viscosity = std::max(physics.min_viscosity, 1e-12f);
    physics.max_viscosity =
        std::max(physics.max_viscosity, physics.min_viscosity);

    init.initial_temperature = std::max(init.initial_temperature, 0.0f);
    init.domain_padding_cells = std::max(init.domain_padding_cells, 1);

    if (settings_changed || temperature_edit) {
        // Copy UI inputs into the command; never capture references to widgets.
        simulation_.edit([settings, temperature_edit](Simulation& sim) {
            sim.settings = settings;
            if (temperature_edit) {
                for (Eigen::Index r = 0; r < sim.grid.t.size(); ++r) {
                    if (boundary::is_liquid(sim.grid.cell_state[r])) {
                        sim.grid.t[r] = *temperature_edit;
                    }
                }
            }
            boundary::apply_environment_temperature(
                sim.grid, settings.physics.environment_temperature);
        });
    }
    if (mesh_changed && snapshot_) {
        mesh_builder_.request(snapshot_, resolution_upfactor, radius_factor,
                              marker_stride);
    }
}

auto Visualizer::material_temperature_c() const
    -> std::optional<std::pair<float, float>> {
    if (!snapshot_) return std::nullopt;
    const auto& grid = snapshot_->grid;
    float minimum = std::numeric_limits<float>::infinity();
    float maximum = -minimum;
    for (Eigen::Index r = 0; r < grid.temperature.size(); ++r) {
        if (!boundary::is_liquid(grid.cell_state[r])) continue;
        minimum = std::min(minimum, grid.temperature[r]);
        maximum = std::max(maximum, grid.temperature[r]);
    }
    if (!std::isfinite(minimum)) return std::nullopt;
    return std::pair{minimum - kelvin_offset, maximum - kelvin_offset};
}

void Visualizer::update_particles() {
    const auto& points = snapshot_->particles.positions;
    const auto& grid = snapshot_->grid;

    polyscope::PointCloud* cloud = nullptr;
    if (polyscope::hasPointCloud("Particles")) {
        cloud = polyscope::getPointCloud("Particles");

        if (cloud->nPoints() == static_cast<std::size_t>(points.rows())) {
            cloud->updatePointPositions(points);
        } else {
            cloud = nullptr;
        }
    }

    if (!cloud) {
        // Re-registering replaces the cloud and drops its quantities.
        cloud = polyscope::registerPointCloud("Particles", points);
        cloud->setPointRadius(0.002);
    }

    // Each particle shows the temperature of the cell it sits in.
    const auto temperature =
        sample_cells(grid.config, grid.temperature, points);
    auto* quantity =
        cloud->getStructureQuantity<polyscope::PointCloudScalarQuantity>(
            "Temperature");
    if (quantity) {
        quantity->updateData(temperature);
    } else {
        quantity = cloud->addScalarQuantity("Temperature", temperature);
        quantity->setColorMap("coolwarm");
        quantity->setEnabled(true);
    }
    quantity->setMapRange(temperature_range(grid.temperature));
}

void Visualizer::update_mesh() {
    const auto& vertices = mesh_snapshot_->vertices;
    const auto& faces = mesh_snapshot_->faces;
    if (faces.rows() == 0) {
        polyscope::removeSurfaceMesh("Fluid Surface", false);
        return;
    }

    const bool first = !polyscope::hasSurfaceMesh("Fluid Surface");
    auto* surface =
        polyscope::registerSurfaceMesh("Fluid Surface", vertices, faces);
    const auto& grid = snapshot_->grid;

    // Reuse the particle sampler: each vertex reads its containing grid cell.
    // Named quantities keep their enabled/color settings across reconstruction.
    const auto add_scalar = [&](const char* name, const auto& values,
                                polyscope::DataType type =
                                    polyscope::DataType::STANDARD) {
        return surface->addVertexScalarQuantity(
            name, sample_cells(grid.config, values, vertices), type);
    };
    auto* temperature = add_scalar("Temperature", grid.temperature);
    temperature->setMapRange(temperature_range(grid.temperature));
    if (first) {
        temperature->setColorMap("coolwarm");
        temperature->setEnabled(true);
    }

    // Simple View coloring: the preset tint at the local material temperature.
    const auto& preset = material_presets[preset_];
    const auto material_temperature = sample_liquid_cells(
        grid.config, grid.temperature, grid.cell_state, vertices);
    std::vector<glm::vec3> appearance(material_temperature.size());
    for (std::size_t p = 0; p < appearance.size(); ++p) {
        appearance[p] = preset.color(material_temperature[p]);
    }
    surface->addVertexColorQuantity("Appearance", appearance);
    add_scalar("Pressure", grid.pressure, polyscope::DataType::SYMMETRIC);
    add_scalar("Viscosity", grid.viscosity);
    add_scalar("Cell State", grid.cell_state, polyscope::DataType::CATEGORICAL);

    std::vector<glm::vec3> velocity(static_cast<std::size_t>(vertices.rows()));
    const char* components[] = {"Velocity X", "Velocity Y", "Velocity Z"};
    for (int axis = 0; axis < 3; ++axis) {
        const auto values = sample_cells(
            grid.config, snapshot_->velocity.vectors.col(axis), vertices);
        surface->addVertexScalarQuantity(components[axis], values,
                                         polyscope::DataType::SYMMETRIC);
        for (std::size_t p = 0; p < velocity.size(); ++p) {
            velocity[p][axis] = values[p];
        }
    }
    std::vector<float> speed(velocity.size());
    for (std::size_t p = 0; p < velocity.size(); ++p) {
        const auto& v = velocity[p];
        speed[p] = std::sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
    }
    surface->addVertexScalarQuantity("Speed", speed,
                                     polyscope::DataType::MAGNITUDE);
    surface->addVertexVectorQuantity("Velocity", velocity);
}

void Visualizer::update() {
    // The Simple View always has the brush; Advanced has the checkbox.
    const bool simple = view_mode_ == ViewMode::Simple;
    const bool brush_enabled = simple || melt_mode_;
    const bool mouse_free = !ImGui::GetIO().WantCaptureMouse;
    const bool mouse_down = ImGui::IsMouseDown(ImGuiMouseButton_Left);

    // Pick once per frame with the brush on: used for the hover preview and
    // for painting.
    polyscope::PickResult world_pos;
    if (brush_enabled) world_pos = pick_scene_under_mouse();

    // Advanced: drag heats, Alt cools, Shift approaches the target.
    // Simple: drag approaches the brush temperature, Alt cools, Shift heats.
    BrushMode mode = simple ? BrushMode::Stabilize : BrushMode::Increase;
    if (ImGui::IsKeyDown(ImGuiKey_LeftAlt)) {
        mode = BrushMode::Decrease;
    } else if (ImGui::IsKeyDown(ImGuiKey_LeftShift)) {
        mode = simple ? BrushMode::Increase : BrushMode::Stabilize;
    }

    // Simple View: a drag paints only if it started on the object; a drag
    // started on the background rotates the camera.
    if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        brush_drag_ = mouse_free && world_pos.isHit;
    }
    if (!mouse_down) brush_drag_ = false;
    const bool painting =
        mouse_down && brush_enabled && mouse_free && (!simple || brush_drag_);

    update_brush_preview(
        brush_enabled && mouse_free && (!mouse_down || painting), world_pos,
        brush_radius_,
        brush_color(mode, simple, base_temperature_kelvin,
                    settings_.physics.environment_temperature));

    if (painting) {
        polyscope::options::doDefaultMouseInteraction = false;

        if (world_pos.isHit) {
            const Eigen::Vector3f center(world_pos.position.x,
                                         world_pos.position.y,
                                         world_pos.position.z);
            // Scale by frame time to avoid framerate dependend speed
            const float amount = brush_strength_ * ImGui::GetIO().DeltaTime;
            const float radius = brush_radius_;
            const float base = base_temperature_kelvin;
            simulation_.edit(
                [center, radius, amount, mode, base](Simulation& sim) {
                    apply_temperature_brush(sim.grid, center, radius, amount,
                                            mode, base);
                });
        }
    } else {
        polyscope::options::doDefaultMouseInteraction = true;
    }

    auto snapshot = simulation_.latest();
    if (snapshot && snapshot->generation == generation_ &&
        snapshot != snapshot_) {
        const bool rebuild = !snapshot_;
        snapshot_ = std::move(snapshot);
        grid_stats_.sample(snapshot_->statistics);
        if (rebuild && snapshot_->source_mesh) {
            const auto& source = *snapshot_->source_mesh;
            polyscope::registerSurfaceMesh("Mesh", source.vertices,
                                           source.faces)
                ->setEnabled(false);
        }
        update_grid(rebuild);
        update_particles();
        style_structures();
        if (rebuild) polyscope::view::resetCameraToHomeView();
        mesh_builder_.request(snapshot_, resolution_upfactor, radius_factor,
                              marker_stride);
        const auto limit = settings_.solver.max_steps;
        if (limit != 0 && snapshot_->step >= limit) running_ = false;
    }

    auto mesh = mesh_builder_.latest();
    if (mesh && mesh->generation == generation_ && mesh != mesh_snapshot_) {
        mesh_snapshot_ = std::move(mesh);
        update_mesh();
        style_structures();
    }
}

void Visualizer::update_grid(bool rebuild) {
    const auto& grid = snapshot_->grid;
    const auto cfg = grid.config;
    const auto& state = grid.cell_state;

    const auto ext = cfg.extents();

    const int nx = ext.x();
    const int ny = ext.y();
    const int nz = ext.z();

    const auto min = cfg.min_corner();
    const auto max = cfg.max_corner();

    const glm::vec3 lower{
        min.x(),
        min.y(),
        min.z(),
    };

    const glm::vec3 upper{
        max.x(),
        max.y(),
        max.z(),
    };

    // Polyscope requires X to vary fastest.
    std::vector<float> values(cfg.size());
    std::vector<float> temperature(cfg.size());

    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const auto index = i + nx * (j + ny * k);
                const auto cell = cfg.cell(i, j, k);

                values[index] = static_cast<float>(state[cell]);
                temperature[index] = grid.temperature[cell];
            }
        }
    }

    // Rebuild after reset if the grid settings changed.
    const bool existing = !rebuild && polyscope::hasVolumeGrid("Fluid Grid");
    auto* ps_grid = existing
                        ? polyscope::getVolumeGrid("Fluid Grid")
                        : polyscope::registerVolumeGrid(
                              "Fluid Grid", glm::uvec3{nx + 1, ny + 1, nz + 1},
                              lower, upper);
    if (!existing) {
        ps_grid->setEnabled(false);
    }

    // Update the existing scalar quantity without replacing it.
    auto* quantity =
        ps_grid->getStructureQuantity<polyscope::VolumeGridCellScalarQuantity>(
            "Cell State");

    if (quantity) {
        quantity->updateData(values);
    } else {
        quantity = ps_grid->addCellScalarQuantity(
            "Cell State", values, polyscope::DataType::CATEGORICAL);

        // Only enable when first created.
        quantity->setEnabled(false);
    }

    auto* temperature_quantity =
        ps_grid->getStructureQuantity<polyscope::VolumeGridCellScalarQuantity>(
            "Temperature");
    if (temperature_quantity) {
        temperature_quantity->updateData(temperature);
    } else {
        temperature_quantity =
            ps_grid->addCellScalarQuantity("Temperature", temperature);
        temperature_quantity->setColorMap("coolwarm");
        temperature_quantity->setEnabled(false);
    }
    temperature_quantity->setMapRange(temperature_range(grid.temperature));
}

void Visualizer::reset() {
    running_ = false;
    snapshot_.reset();
    mesh_snapshot_.reset();
    // Discard old render geometry immediately; stale worker results are
    // filtered by generation even when an old timestep/reconstruction is still
    // finishing.
    polyscope::removeSurfaceMesh("Fluid Surface", false);
    polyscope::removeSurfaceMesh("Mesh", false);
    polyscope::removePointCloud("Particles", false);
    polyscope::removeVolumeGrid("Fluid Grid", false);
    simulation_.reset(mesh_path_, settings_, ++generation_);
    grid_stats_.reset(simulation_);
}

}  // namespace visualization
