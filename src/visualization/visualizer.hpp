#pragma once

#include <polyscope/types.h>

#include <array>
#include <optional>
#include <utility>

#include "grid_stats_panel.hpp"
#include "runners.hpp"

// forward declaration
struct Simulation;

namespace visualization {

struct Visualizer {
    explicit Visualizer(Simulation& sim);
    ~Visualizer();

    Visualizer(const Visualizer&) = delete;
    Visualizer& operator=(const Visualizer&) = delete;

    void run();

   private:
    // UI settings are separate from the worker-owned live simulation.
    SimulationSettings settings_;
    std::filesystem::path mesh_path_;
    std::size_t generation_ = 0;
    std::shared_ptr<const SimulationSnapshot> snapshot_;
    std::shared_ptr<const MeshSnapshot> mesh_snapshot_;
    SimulationRunner simulation_;
    MeshBuilderRunner mesh_builder_;

    GridStatisticsPanel grid_stats_;

    int resolution_upfactor = 2;
    float radius_factor = 1.5f;
    int marker_stride = 1;

    bool melt_mode_ = true;
    float base_temperature_kelvin = 353.15f;  // Shift brush target: 80 C
    // Melt brush: world-space radius (m) and peak rate at the center (K/s).
    float brush_radius_ = 0.1f;
    float brush_strength_ = 500.f;
    bool running_ = false;

    // Simple View: reduced demo UI with material presets and a styled scene.
    enum class ViewMode { Simple, Advanced };
    ViewMode view_mode_ = ViewMode::Simple;
    std::size_t preset_ = 0;
    // Simple View paints only while a drag started on the object.
    bool brush_drag_ = false;

    // Polyscope look before the Simple View changed it, restored in Advanced.
    struct SceneDefaults {
        std::array<float, 4> background;
        polyscope::GroundPlaneMode ground_mode;
        polyscope::GroundPlaneHeightMode ground_height_mode;
        float ground_height;
        float shadow_darkness;
    } scene_defaults_{};

    void init();
    void update();
    void reset();
    void callback();
    void draw_controls();
    void draw_advanced_settings(bool& settings_changed, bool& mesh_changed,
                                std::optional<float>& temperature_edit);
    // Clamps settings and sends changes to the simulation worker.
    void commit_settings(bool settings_changed, bool mesh_changed,
                         std::optional<float> temperature_edit);
    // Min/max temperature (C) of the liquid cells in the latest snapshot.
    auto material_temperature_c() const
        -> std::optional<std::pair<float, float>>;

    // Simple View (visualizer_simple.cpp)
    void draw_mode_switch();
    void draw_simple_controls();
    void apply_preset(std::size_t index);   // settings and brush only
    void select_preset(std::size_t index);  // apply_preset + reset
    void apply_view_style();
    void style_structures();
    void load_mesh(std::filesystem::path);
    void update_particles();
    void update_grid(bool rebuild = false);
    void update_mesh();
};

}  // namespace visualization
