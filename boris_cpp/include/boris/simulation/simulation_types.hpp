#pragma once

#include <vector>

#include "boris/mechanisms/boris.hpp"
#include "boris/core/yee_field.hpp"

namespace boris {

struct PredictionInput {
    YeeField electric;
    YeeField magnetic;
    std::vector<Particle> particles;
};

struct PredictionResult {
    YeeField magnetic_next;
    YeeField electric_half;
    std::vector<Particle> particles_next;
    std::vector<double> density_next;
    std::vector<Vec3> bulk_velocity_next;
};

struct CorrectionInput {
    YeeField magnetic;
    YeeField electric_half;
    std::vector<double> density;
    std::vector<Vec3> bulk_velocity;
    YeeField electron_pressure_gradient;
};

struct CorrectionResult {
    YeeField magnetic;
    YeeField electric;
};

struct SimulationState {
    YeeField electric;
    YeeField magnetic;
    std::vector<Particle> particles;
};

struct EnergySnapshot {
    double time = 0.0;
    double particle_kinetic = 0.0;
    double electric_field = 0.0;
    double magnetic_field = 0.0;
    double total = 0.0;
};

struct SimulationResult {
    SimulationState final_state;
    std::vector<EnergySnapshot> energy_history;
};

}  // namespace boris
