#pragma once

#include <stdexcept>
#include <utility>

#include "boris/simulation/constants.hpp"
#include "boris/simulation/function.hpp"
#include "boris/simulation/simulation_types.hpp"

namespace boris {

// Second predictor: use the first predictor's moments and half-step electric
// field, but recompute fields and particle motion from the original time level.
inline PredictionResult predict_second(const PeriodicGrid& grid, const PredictionInput& input,
                                       const PredictionResult& first, double dt,
                                       const SimulationConstants& constants = default_constants) {
    if (!(dt > 0.0)) throw std::invalid_argument("timestep must be positive");
    input.electric.validate_size(grid.size(), "input electric field arrays must match grid size");
    input.magnetic.validate_size(grid.size(), "input magnetic field arrays must match grid size");
    if (first.electric_half.size() != grid.size() || first.density_next.size() != grid.size() ||
        first.bulk_velocity_next.size() != grid.size() ||
        first.particles_next.size() != input.particles.size()) {
        throw std::invalid_argument("first-prediction result arrays must match input and grid sizes");
    }

    PredictionResult result;
    double density_sum = 0.0;
    for (double n : first.density_next) density_sum += n;
    if (!(density_sum > 0.0)) {
        throw std::invalid_argument("second prediction requires at least one live particle");
    }
    const double density_floor = density_sum / static_cast<double>(grid.size()) * 1e-12;
    std::vector<double> density = first.density_next;
    for (double& value : density) {
        if (!(value > 0.0)) value = density_floor;
    }

    result.magnetic_next = faraday(grid, input.magnetic, first.electric_half, dt);
    const YeeField electric_next =
        compute_electric(grid, result.magnetic_next, density, first.bulk_velocity_next, constants);
    result.electric_half = YeeField(grid.size());
    YeeField magnetic_half(grid.size());
    for (std::size_t cell = 0; cell < grid.size(); ++cell) {
        result.electric_half.x[cell] = 0.5 * (input.electric.x[cell] + electric_next.x[cell]);
        result.electric_half.y[cell] = 0.5 * (input.electric.y[cell] + electric_next.y[cell]);
        result.electric_half.z[cell] = 0.5 * (input.electric.z[cell] + electric_next.z[cell]);
        magnetic_half.x[cell] = 0.5 * (input.magnetic.x[cell] + result.magnetic_next.x[cell]);
        magnetic_half.y[cell] = 0.5 * (input.magnetic.y[cell] + result.magnetic_next.y[cell]);
        magnetic_half.z[cell] = 0.5 * (input.magnetic.z[cell] + result.magnetic_next.z[cell]);
    }

    result.particles_next = input.particles;
    for (Particle& particle : result.particles_next) {
        if (!particle.alive) continue;
        const Vec3 old_position = particle.position;
        Vec3 half_position = add(old_position, multiply(particle.velocity, 0.5 * dt));
        half_position.y = old_position.y;
        half_position.z = old_position.z;
        half_position = grid.wrap_position(half_position);
        const Vec3 electric = interpolate_electric_cic(grid, result.electric_half, half_position);
        const Vec3 magnetic = interpolate_magnetic_cic(grid, magnetic_half, half_position);
        push(particle, dt, electric, magnetic);
        Vec3 next_position = add(half_position, multiply(particle.velocity, 0.5 * dt));
        next_position.y = old_position.y;
        next_position.z = old_position.z;
        particle.position = grid.wrap_position(next_position);
    }

    DepositedMoments next_moments = deposit_particle_moments(grid, result.particles_next);
    result.density_next = std::move(next_moments.density);
    result.bulk_velocity_next = std::move(next_moments.bulk_velocity);
    return result;
}

}  // namespace boris
