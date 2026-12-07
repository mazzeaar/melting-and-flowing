#pragma once

#include <Eigen/Core>
#include <cstddef>

struct SimulationSettings {
    struct GridSettings {
        Eigen::Vector3f origin = Eigen::Vector3f::Zero();
        Eigen::Vector3i cell_counts = Eigen::Vector3i::Constant(20);
        float cell_size = 1.0f / 32.0f;
    } grid;

    struct SolverSettings {
        float dt = 1.0f / 60.0f;
        float cfl = 0.5f;
        std::size_t max_substeps = 1024;  // for eigen solvers
        std::size_t max_steps = 0;

        int max_solver_iterations = 1000;
        float solver_tolerance = 1e-6f;
    } solver;

    struct VisualizerSettings {
        float resolution_upfactor = 2.f;
        float radius_factor = 1.5f;
    } visualizer;

    struct PhysicsSettings {
        float gravity = -9.81f;
        float density = 1000.0f;
        // Demonstration defaults for a cold, very viscous material.
        float diffusivity = 1e-4f;
        float environment_temperature = 293.15f;  // 20 C, maintained in air

        // One viscosity law: nu(T_ref) = nu_ref, clamped to these limits.
        // The solver uses kinematic viscosity (m^2/s), not dynamic viscosity.
        float reference_temperature = 333.15f;  // soft at 60 C
        float reference_viscosity = 1.0f;
        float thermal_sensitivity = 0.3f;
        float min_viscosity = 1e-2f;
        float max_viscosity = 1e4f;
    } physics;

    struct InitializationSettings {
        float initial_temperature = 293.15f;
        // One cell is reserved in the base grid; extra padding enlarges it.
        int domain_padding_cells = 1;
    } initialization;
};
