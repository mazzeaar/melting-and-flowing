// Simple View: a reduced demo UI with material presets, two temperatures and a
// styled scene. The Advanced view (visualizer.cpp) keeps every debug setting.

#include <imgui.h>
#include <polyscope/options.h>
#include <polyscope/point_cloud.h>
#include <polyscope/polyscope.h>
#include <polyscope/surface_mesh.h>
#include <polyscope/view.h>
#include <polyscope/volume_grid.h>

#include <algorithm>
#include <cstddef>
#include <optional>
#include <string>

#include "material_presets.hpp"
#include "simulation/simulation.hpp"
#include "visualizer.hpp"

namespace visualization {

namespace {

auto to_imgui(const glm::vec3& c, float alpha = 1.f) -> ImVec4 {
    return {c.x, c.y, c.z, alpha};
}

// Background and panel colors of the Simple View.
constexpr std::array<float, 4> simple_background{0.075f, 0.085f, 0.105f, 1.f};
const ImVec4 panel_background{0.11f, 0.12f, 0.15f, 0.94f};
const ImVec4 accent{0.95f, 0.50f, 0.20f, 1.f};
const ImVec4 accent_hovered{1.00f, 0.60f, 0.30f, 1.f};
const ImVec4 muted_text{0.62f, 0.65f, 0.72f, 1.f};

}  // namespace

void Visualizer::draw_mode_switch() {
    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    ImGui::SetNextWindowPos(
        ImVec2(viewport->WorkPos.x + 0.5f * viewport->WorkSize.x,
               viewport->WorkPos.y + 10.f),
        ImGuiCond_Always, ImVec2(0.5f, 0.f));
    ImGui::SetNextWindowBgAlpha(0.9f);

    constexpr auto flags =
        ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize |
        ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings |
        ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav;

    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 12.f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(6.f, 6.f));
    ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, 8.f);
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(4.f, 4.f));
    ImGui::PushStyleColor(ImGuiCol_WindowBg, panel_background);

    if (ImGui::Begin("##view_mode", nullptr, flags)) {
        const float width = 7.f * ImGui::GetFontSize();
        const auto segment = [&](const char* label, ViewMode mode) {
            const bool active = view_mode_ == mode;
            if (active) {
                ImGui::PushStyleColor(ImGuiCol_Button, accent);
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent_hovered);
                ImGui::PushStyleColor(ImGuiCol_ButtonActive, accent);
            } else {
                ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0, 0, 0, 0));
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered,
                                      ImVec4(1, 1, 1, 0.08f));
                ImGui::PushStyleColor(ImGuiCol_ButtonActive,
                                      ImVec4(1, 1, 1, 0.14f));
            }
            if (ImGui::Button(label, ImVec2(width, 0.f))) view_mode_ = mode;
            ImGui::PopStyleColor(3);
        };
        segment("Simple", ViewMode::Simple);
        ImGui::SameLine();
        segment("Advanced", ViewMode::Advanced);
    }
    ImGui::End();

    ImGui::PopStyleColor();
    ImGui::PopStyleVar(4);
}

void Visualizer::draw_simple_controls() {
    auto& physics = settings_.physics;
    const auto& preset = material_presets[preset_];
    bool settings_changed = false;

    const ImGuiViewport* viewport = ImGui::GetMainViewport();
    const float margin = 16.f;
    ImGui::SetNextWindowPos(
        ImVec2(viewport->WorkPos.x + margin, viewport->WorkPos.y + margin),
        ImGuiCond_Always);
    // Height 0: auto-fit to the content every frame.
    ImGui::SetNextWindowSize(ImVec2(22.f * ImGui::GetFontSize(), 0.f),
                             ImGuiCond_Always);

    constexpr auto flags = ImGuiWindowFlags_NoTitleBar |
                           ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
                           ImGuiWindowFlags_NoCollapse |
                           ImGuiWindowFlags_NoSavedSettings;

    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 14.f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(18.f, 16.f));
    ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, 7.f);
    ImGui::PushStyleVar(ImGuiStyleVar_GrabRounding, 7.f);
    ImGui::PushStyleVar(ImGuiStyleVar_FramePadding, ImVec2(10.f, 6.f));
    ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, ImVec2(8.f, 8.f));
    ImGui::PushStyleColor(ImGuiCol_WindowBg, panel_background);
    ImGui::PushStyleColor(ImGuiCol_SliderGrab, accent);
    ImGui::PushStyleColor(ImGuiCol_SliderGrabActive, accent_hovered);

    if (ImGui::Begin("Melting & Flowing##simple", nullptr, flags)) {
        const float full_width = ImGui::GetContentRegionAvail().x;

        // Title
        ImGui::PushFont(nullptr, ImGui::GetStyle().FontSizeBase * 1.45f);
        ImGui::TextUnformatted("Melting & Flowing");
        ImGui::PopFont();
        ImGui::PushStyleColor(ImGuiCol_Text, muted_text);
        ImGui::TextUnformatted("Heat it, watch it flow.");
        ImGui::PopStyleColor();
        ImGui::Spacing();

        // Playback
        const float half =
            0.5f * (full_width - ImGui::GetStyle().ItemSpacing.x);
        ImGui::PushStyleColor(ImGuiCol_Button, accent);
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, accent_hovered);
        ImGui::PushStyleColor(ImGuiCol_ButtonActive, accent);
        if (ImGui::Button(running_ ? "Pause" : "Play", ImVec2(half, 0.f))) {
            running_ = !running_;
            simulation_.set_running(running_);
        }
        ImGui::PopStyleColor(3);
        ImGui::SameLine();
        if (ImGui::Button("Reset", ImVec2(half, 0.f))) reset();

        // Material presets
        ImGui::Spacing();
        ImGui::SeparatorText("Material");
        ImGui::PushStyleVar(ImGuiStyleVar_SelectableTextAlign,
                            ImVec2(0.f, 0.5f));
        for (std::size_t i = 0; i < material_presets.size(); ++i) {
            const auto& option = material_presets[i];
            ImGui::PushID(static_cast<int>(i));
            const float swatch = ImGui::GetFrameHeight();
            ImGui::ColorButton(
                "##swatch", to_imgui(option.cold_color),
                ImGuiColorEditFlags_NoTooltip | ImGuiColorEditFlags_NoDragDrop,
                ImVec2(swatch, swatch));
            ImGui::SameLine();
            if (ImGui::Selectable(option.name, i == preset_,
                                  ImGuiSelectableFlags_None,
                                  ImVec2(0.f, swatch)) &&
                i != preset_) {
                select_preset(i);
            }
            ImGui::PopID();
        }
        ImGui::PopStyleVar();
        ImGui::PushStyleColor(ImGuiCol_Text, muted_text);
        ImGui::TextWrapped("%s Starts at %.0f C, melts at %.0f C.",
                           preset.description, preset.start_c,
                           preset.melts_at_c);
        ImGui::PopStyleColor();

        // Temperatures
        ImGui::Spacing();
        ImGui::SeparatorText("Temperature");
        ImGui::PushItemWidth(full_width);

        ImGui::TextUnformatted("Room");
        float room_c = physics.environment_temperature - kelvin_offset;
        if (ImGui::SliderFloat("##room", &room_c, preset.room_min_c,
                               preset.room_max_c, "%.0f C")) {
            physics.environment_temperature = room_c + kelvin_offset;
            settings_changed = true;
        }

        ImGui::TextUnformatted("Brush");
        float brush_c = base_temperature_kelvin - kelvin_offset;
        if (ImGui::SliderFloat("##brush", &brush_c, preset.brush_min_c,
                               preset.brush_max_c, "%.0f C")) {
            base_temperature_kelvin = brush_c + kelvin_offset;
        }

        ImGui::TextUnformatted("Brush size");
        ImGui::SliderFloat("##brush_size", &brush_radius_, 0.02f, 0.3f,
                           "%.2f m", ImGuiSliderFlags_Logarithmic);
        brush_radius_ = std::max(brush_radius_, 1e-3f);
        ImGui::PopItemWidth();

        if (const auto range = material_temperature_c()) {
            ImGui::Spacing();
            ImGui::Text("Object: %.0f .. %.0f C", range->first, range->second);
        } else {
            ImGui::TextDisabled("Loading...");
        }

        // Controls
        ImGui::Spacing();
        ImGui::Separator();
        ImGui::PushStyleColor(ImGuiCol_Text, muted_text);
        ImGui::TextWrapped(
            "Drag on the object: set it to the brush temperature\n"
            "Alt + drag: cool | Shift + drag: heat\n"
            "Drag the background: rotate | Scroll: zoom");
        ImGui::PopStyleColor();
    }
    ImGui::End();

    ImGui::PopStyleColor(3);
    ImGui::PopStyleVar(6);

    commit_settings(settings_changed, false, std::nullopt);
}

void Visualizer::apply_preset(std::size_t index) {
    preset_ = std::min(index, material_presets.size() - 1);
    const auto& preset = material_presets[preset_];
    preset.apply(settings_);
    base_temperature_kelvin = preset.brush_c + kelvin_offset;
    brush_strength_ = preset.brush_strength;
}

void Visualizer::select_preset(std::size_t index) {
    // A fresh object at the preset's start temperature; keep playing if the
    // demo was running.
    const bool was_running = running_;
    apply_preset(index);
    reset();
    if (was_running) {
        running_ = true;
        simulation_.set_running(true);
    }
}

void Visualizer::apply_view_style() {
    namespace options = polyscope::options;
    const bool simple = view_mode_ == ViewMode::Simple;

    options::buildDefaultGuiPanels = !simple;
    options::openImGuiWindowForUserCallback = !simple;

    if (simple) {
        polyscope::view::bgColor = simple_background;
        options::groundPlaneMode = polyscope::GroundPlaneMode::ShadowOnly;
        options::groundPlaneHeightMode =
            polyscope::GroundPlaneHeightMode::Manual;
        options::groundPlaneHeight = settings_.grid.origin.y();
        // No SSAA: it multiplies the pixel count (and the shadow blur passes)
        // by ssaa^2, which made this view much slower than Advanced.
        options::shadowDarkness = 0.45f;
    } else {
        polyscope::view::bgColor = scene_defaults_.background;
        options::groundPlaneMode = scene_defaults_.ground_mode;
        options::groundPlaneHeightMode = scene_defaults_.ground_height_mode;
        options::groundPlaneHeight = scene_defaults_.ground_height;
        options::shadowDarkness = scene_defaults_.shadow_darkness;
    }
    polyscope::requestRedraw();

    style_structures();

    // Advanced: back to polyscope's flat clay once, on the switch only, so
    // material changes made in the polyscope panel are kept.
    if (!simple && polyscope::hasSurfaceMesh("Fluid Surface")) {
        auto* surface = polyscope::getSurfaceMesh("Fluid Surface");
        if (surface->getShadeStyle() != polyscope::MeshShadeStyle::Flat) {
            surface->setSmoothShade(false);
        }
        if (surface->getMaterial() != "clay") surface->setMaterial("clay");
    }
}

void Visualizer::style_structures() {
    const bool simple = view_mode_ == ViewMode::Simple;

    // Simple shows only the surface; Advanced restores the debug defaults.
    if (polyscope::hasPointCloud("Particles")) {
        polyscope::getPointCloud("Particles")->setEnabled(!simple);
    }
    if (simple) {
        if (polyscope::hasVolumeGrid("Fluid Grid")) {
            polyscope::getVolumeGrid("Fluid Grid")->setEnabled(false);
        }
        if (polyscope::hasSurfaceMesh("Mesh")) {
            polyscope::getSurfaceMesh("Mesh")->setEnabled(false);
        }
    }

    if (!polyscope::hasSurfaceMesh("Fluid Surface")) return;
    auto* surface = polyscope::getSurfaceMesh("Fluid Surface");
    surface->setEnabled(true);
    // setSmoothShade/setMaterial always refresh the mesh (geometry and shader
    // rebuild), so only call them on an actual change. Polyscope keeps both
    // across re-registrations, so this triggers once per switch or preset.
    if (simple) {
        if (surface->getShadeStyle() != polyscope::MeshShadeStyle::Smooth) {
            surface->setSmoothShade(true);
        }
        const std::string matcap = material_presets[preset_].matcap;
        if (surface->getMaterial() != matcap) surface->setMaterial(matcap);
    }

    const char* shown = simple ? "Appearance" : "Temperature";
    if (auto* quantity = surface->getQuantity(shown)) {
        // Color and scalar quantities are dominant: enabling one hides the
        // others.
        quantity->setEnabled(true);
    }
}

}  // namespace visualization
