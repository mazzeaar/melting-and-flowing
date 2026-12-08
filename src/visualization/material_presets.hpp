#pragma once

#include <algorithm>
#include <array>
#include <glm/vec3.hpp>

#include "simulation/settings.hpp"

namespace visualization {

inline constexpr float kelvin_offset = 273.15f;

// Demo materials for the Simple View. The numbers are tuned to look plausible
// on the demo grid, not to be physically accurate: kinematic viscosity follows
// nu = nu_ref * exp(-beta * (T - T_ref)), clamped to [nu_min, nu_max].
struct MaterialPreset {
    const char* name;
    const char* description;

    // Physics
    float start_c;           // initial material temperature
    float melts_at_c;        // reference temperature
    float melted_viscosity;  // viscosity at the reference temperature
    float sensitivity;       // thermal sensitivity beta (1/K)
    float min_viscosity;
    float max_viscosity;
    float density;
    float diffusivity;

    // Simple View defaults and slider ranges
    float room_c;
    float brush_c;
    float room_min_c, room_max_c;
    float brush_min_c, brush_max_c;
    float brush_strength;  // K/s at the brush center

    // Appearance: polyscope matcap, tinted from cold to hot between the two
    // temperatures.
    const char* matcap;
    glm::vec3 cold_color;
    glm::vec3 hot_color;
    float color_from_c;
    float color_to_c;

    [[nodiscard]] auto color(float temperature_kelvin) const -> glm::vec3 {
        const float c = temperature_kelvin - kelvin_offset;
        const float x = std::clamp(
            (c - color_from_c) / (color_to_c - color_from_c), 0.f, 1.f);
        const float s = x * x * (3.f - 2.f * x);
        return cold_color + s * (hot_color - cold_color);
    }

    // Only physics and the initial temperature; grid and solver stay as they
    // are.
    void apply(SimulationSettings& settings) const {
        auto& physics = settings.physics;
        physics.reference_temperature = melts_at_c + kelvin_offset;
        physics.reference_viscosity = melted_viscosity;
        physics.thermal_sensitivity = sensitivity;
        physics.min_viscosity = min_viscosity;
        physics.max_viscosity = max_viscosity;
        physics.density = density;
        physics.diffusivity = diffusivity;
        physics.environment_temperature = room_c + kelvin_offset;
        settings.initialization.initial_temperature = start_c + kelvin_offset;
    }
};

// Not constexpr: glm constructors are not guaranteed to be constexpr.
inline const std::array material_presets{
    MaterialPreset{
        .name = "Ice",
        .description = "Frozen water: melts sharply into a runny liquid.",
        .start_c = -15.f,
        .melts_at_c = 0.f,
        .melted_viscosity = 1e-2f,
        .sensitivity = 2.0f,
        .min_viscosity = 1e-3f,
        .max_viscosity = 1e4f,
        .density = 917.f,
        .diffusivity = 1e-4f,
        .room_c = 20.f,
        .brush_c = 60.f,
        .room_min_c = -30.f,
        .room_max_c = 50.f,
        .brush_min_c = -40.f,
        .brush_max_c = 100.f,
        .brush_strength = 300.f,
        .matcap = "candy",
        .cold_color = {0.86f, 0.94f, 1.00f},
        .hot_color = {0.30f, 0.58f, 0.95f},
        .color_from_c = -3.f,
        .color_to_c = 5.f,
    },
    MaterialPreset{
        .name = "Chocolate",
        .description = "Softens quickly in a warm hand.",
        .start_c = 15.f,
        .melts_at_c = 34.f,
        .melted_viscosity = 0.5f,
        .sensitivity = 0.6f,
        .min_viscosity = 5e-2f,
        .max_viscosity = 1e4f,
        .density = 1300.f,
        .diffusivity = 5e-5f,
        .room_c = 22.f,
        .brush_c = 60.f,
        .room_min_c = -20.f,
        .room_max_c = 60.f,
        .brush_min_c = -20.f,
        .brush_max_c = 100.f,
        .brush_strength = 300.f,
        .matcap = "candy",
        .cold_color = {0.30f, 0.17f, 0.09f},
        .hot_color = {0.52f, 0.31f, 0.17f},
        .color_from_c = 25.f,
        .color_to_c = 40.f,
    },
    MaterialPreset{
        .name = "Honey",
        .description = "Thick when cold, slowly creeps at room temperature.",
        .start_c = 5.f,
        .melts_at_c = 35.f,
        .melted_viscosity = 0.5f,
        .sensitivity = 0.25f,
        .min_viscosity = 5e-2f,
        .max_viscosity = 1e4f,
        .density = 1420.f,
        .diffusivity = 5e-5f,
        .room_c = 20.f,
        .brush_c = 70.f,
        .room_min_c = -20.f,
        .room_max_c = 60.f,
        .brush_min_c = -20.f,
        .brush_max_c = 100.f,
        .brush_strength = 300.f,
        .matcap = "candy",
        .cold_color = {0.72f, 0.38f, 0.05f},
        .hot_color = {0.98f, 0.70f, 0.18f},
        .color_from_c = 5.f,
        .color_to_c = 45.f,
    },
    MaterialPreset{
        .name = "Candle wax",
        .description = "Solid at room temperature, drips when heated.",
        .start_c = 20.f,
        .melts_at_c = 60.f,
        .melted_viscosity = 1.0f,
        .sensitivity = 0.3f,
        .min_viscosity = 1e-2f,
        .max_viscosity = 1e4f,
        .density = 900.f,
        .diffusivity = 1e-4f,
        .room_c = 20.f,
        .brush_c = 90.f,
        .room_min_c = -20.f,
        .room_max_c = 100.f,
        .brush_min_c = -20.f,
        .brush_max_c = 150.f,
        .brush_strength = 500.f,
        .matcap = "wax",
        .cold_color = {0.95f, 0.92f, 0.84f},
        .hot_color = {1.00f, 0.82f, 0.55f},
        .color_from_c = 45.f,
        .color_to_c = 75.f,
    },
    MaterialPreset{
        .name = "Metal",
        .description =
            "Aluminium: glows orange, then quickly solidifies again.",
        .start_c = 20.f,
        .melts_at_c = 660.f,
        .melted_viscosity = 1e-2f,
        .sensitivity = 0.15f,
        .min_viscosity = 1e-3f,
        .max_viscosity = 1e4f,
        .density = 2700.f,
        .diffusivity = 1e-3f,
        .room_c = 20.f,
        .brush_c = 900.f,
        .room_min_c = -30.f,
        .room_max_c = 800.f,
        .brush_min_c = -50.f,
        .brush_max_c = 1500.f,
        .brush_strength = 3000.f,
        .matcap = "candy",
        .cold_color = {0.62f, 0.64f, 0.68f},
        .hot_color = {1.00f, 0.42f, 0.08f},
        .color_from_c = 300.f,
        .color_to_c = 700.f,
    },
};

}  // namespace visualization
