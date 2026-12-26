#pragma once

#include <stdexcept>
#include <vector>

#include "boris/simulation/correction.hpp"
#include "boris/simulation/prediction_first.hpp"
#include "boris/simulation/prediction_second.hpp"

namespace boris {

// Dimensionless 1D energy with unit transverse area:
// sum_p m_p |v_p|^2/2 + dx/2 * sum_i (|E_i|^2 + |B_i|^2).
inline EnergySnapshot calculate_energy(const PeriodicGrid& grid, const SimulationState& state,
                                       double time) {
    state.electric.validate_size(grid.size(), "electric field arrays must match grid size");
    state.magnetic.validate_size(grid.size(), "magnetic field arrays must match grid size");
    EnergySnapshot result;
    result.time = time;
    for (const Particle& particle : state.particles) {
        if (!particle.alive) continue;
        result.particle_kinetic +=
            0.5 * particle.mass * dot(particle.velocity, particle.velocity);
    }
    const double dx = grid.spacing().x;
    for (std::size_t i = 0; i < grid.size(); ++i) {
        result.electric_field += 0.5 * dx *
            (state.electric.x[i] * state.electric.x[i] +
             state.electric.y[i] * state.electric.y[i] +
             state.electric.z[i] * state.electric.z[i]);
        result.magnetic_field += 0.5 * dx *
            (state.magnetic.x[i] * state.magnetic.x[i] +
             state.magnetic.y[i] * state.magnetic.y[i] +
             state.magnetic.z[i] * state.magnetic.z[i]);
    }
    result.total = result.particle_kinetic + result.electric_field + result.magnetic_field;
    return result;
}

// Run repeated first-predictor, second-predictor, and correction passes.
// The energy history contains the initial state plus one sample per completed step.
inline SimulationResult run_simulation(const PeriodicGrid& grid, const SimulationState& initial,
                                       std::size_t steps, double dt,
                                       const SimulationConstants& constants = default_constants) {
    if (!(dt > 0.0)) throw std::invalid_argument("timestep must be positive");
    initial.electric.validate_size(grid.size(), "electric field arrays must match grid size");
    initial.magnetic.validate_size(grid.size(), "magnetic field arrays must match grid size");

    SimulationResult result;
    result.final_state = initial;
    result.energy_history.reserve(steps + 1);
    result.energy_history.push_back(calculate_energy(grid, result.final_state, 0.0));

    std::vector<double> pressure(result.final_state.magnetic.size(), 0.0);
    for (std::size_t step = 0; step < steps; ++step) {
        PredictionInput input;
        input.electric = result.final_state.electric;
        input.magnetic = result.final_state.magnetic;
        input.particles = result.final_state.particles;

        const PredictionResult first = predict_first(grid, input, dt, constants);
        const PredictionResult second = predict_second(grid, input, first, dt, constants);

        for (std::size_t i = 0; i < pressure.size(); ++i) {
            pressure[i] = constants.electron_temperature * second.density_next[i];
        }
        CorrectionInput correction_input;
        correction_input.magnetic = result.final_state.magnetic;
        correction_input.electric_half = second.electric_half;
        correction_input.density = second.density_next;
        correction_input.bulk_velocity = second.bulk_velocity_next;
        correction_input.electron_pressure_gradient = gradient_nodes_to_electric(grid, pressure);
        const CorrectionResult corrected =
            correct_fields(grid, correction_input, dt, constants.resistivity, constants.viscosity);

        result.final_state.electric = corrected.electric;
        result.final_state.magnetic = corrected.magnetic;
        result.final_state.particles = second.particles_next;
        result.energy_history.push_back(
            calculate_energy(grid, result.final_state, (step + 1) * dt));
    }
    return result;
}

}  // namespace boris
