#pragma once

#include <stdexcept>
#include <vector>
#include <cmath>

#include "boris/simulation/constants.hpp"
#include "boris/simulation/field_operators.hpp"
#include "boris/mechanisms/cic.hpp"

namespace boris {

struct DepositedMoments {
    std::vector<double> density;
    std::vector<Vec3> bulk_velocity;
};

// CIC-deposit particle weights and weighted velocities at x nodes, then
// normalize the velocity moment by density to obtain the grid bulk velocity.
inline DepositedMoments deposit_particle_moments(const PeriodicGrid& grid,
                                                 const std::vector<Particle>& particles) {
    DepositedMoments result{std::vector<double>(grid.size(), 0.0),
                            std::vector<Vec3>(grid.size(), Vec3{})};
    for (const Particle& particle : particles) {
        if (!particle.alive) continue;
        const double particle_weight = std::abs(particle.charge);
        for (const CicPointWeight& item : cic_node_weights(grid, particle.position)) {
            const double weighted = particle_weight * item.weight;
            result.density[item.cell] += weighted;
            result.bulk_velocity[item.cell] =
                add(result.bulk_velocity[item.cell], multiply(particle.velocity, weighted));
        }
    }
    // normalized u - mean velocity
    for (std::size_t cell = 0; cell < grid.size(); ++cell) {
        if (result.density[cell] > 0.0) {
            result.bulk_velocity[cell] = multiply(result.bulk_velocity[cell],
                                                  1.0 / result.density[cell]);
        }
    }
    return result;
}

// Faraday's law: B(t + dt) = B(t) - dt * curl(E).
inline YeeField faraday(const PeriodicGrid& grid, const YeeField& magnetic,
                        const YeeField& electric, double dt) {
    if (!(dt > 0.0)) throw std::invalid_argument("timestep must be positive");
    magnetic.validate_size(grid.size(), "magnetic field arrays must match grid size");
    const YeeField curl_e = curl_electric_to_magnetic(grid, electric);
    YeeField result(grid.size());
    for (std::size_t i = 0; i < grid.size(); ++i) {
        result.x[i] = magnetic.x[i] - dt * curl_e.x[i];
        result.y[i] = magnetic.y[i] - dt * curl_e.y[i];
        result.z[i] = magnetic.z[i] - dt * curl_e.z[i];
    }
    return result;
}

// Generalized Ohm's law for isotropic, isothermal electrons:
// E = -u x B + (curl B)/N - Te grad(ln N) + eta curl B - nu laplacian(curl B).
// Te is constant and Pe = N Te, so div(Pe)/N = Te grad(ln N).
inline YeeField compute_electric(
    const PeriodicGrid& grid,
    const YeeField& magnetic,
    const std::vector<double>& density,
    const std::vector<Vec3>& bulk_velocity,
    const SimulationConstants& constants = default_constants) {
    magnetic.validate_size(grid.size(), "magnetic field arrays must match grid size");
    if (density.size() != grid.size() || bulk_velocity.size() != grid.size()) {
        throw std::invalid_argument("field arrays must match grid size");
    }

    const YeeField curl_b = curl_magnetic_to_electric(grid, magnetic);
    const YeeField grad_n = gradient_nodes_to_electric(grid, density);
    const YeeField lap_curl_b = laplacian_electric_locations(grid, curl_b);
    YeeField result(grid.size());
    const double dx = grid.spacing().x;
    for (int i = 0; i < grid.cells[0]; ++i) {
        const std::size_t cell = grid.index(i, 0, 0);
        const Vec3 ex_position{grid.origin.x + (i + 0.5) * dx, grid.origin.y, grid.origin.z};
        const Vec3 node_position{grid.origin.x + i * dx, grid.origin.y, grid.origin.z};
        const Vec3 u_ex = interpolate_cic_node_vector(grid, bulk_velocity, ex_position);
        const Vec3 u_node = bulk_velocity[cell];
        const Vec3 b_ex = interpolate_magnetic_cic(grid, magnetic, ex_position);
        const Vec3 b_node = interpolate_magnetic_cic(grid, magnetic, node_position);
        const double n_ex = interpolate_cic_scalar(grid, density, ex_position, 0.0);
        const double n_node = density[cell];
        if (!(n_ex > 0.0 && n_node > 0.0)) {
            throw std::invalid_argument("density must be positive");
        }

        result.x[cell] = -cross(u_ex, b_ex).x + curl_b.x[cell] / n_ex -
                         constants.electron_temperature * grad_n.x[cell] / n_ex +
                         constants.resistivity * curl_b.x[cell] -
                         constants.viscosity * lap_curl_b.x[cell];
        result.y[cell] = -cross(u_node, b_node).y + curl_b.y[cell] / n_node -
                         constants.electron_temperature * grad_n.y[cell] / n_node +
                         constants.resistivity * curl_b.y[cell] -
                         constants.viscosity * lap_curl_b.y[cell];
        result.z[cell] = -cross(u_node, b_node).z + curl_b.z[cell] / n_node -
                         constants.electron_temperature * grad_n.z[cell] / n_node +
                         constants.resistivity * curl_b.z[cell] -
                         constants.viscosity * lap_curl_b.z[cell];
    }
    return result;
}

}  // namespace boris
