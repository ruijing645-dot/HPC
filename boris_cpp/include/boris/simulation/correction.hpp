#pragma once

#include <stdexcept>

#include "boris/simulation/function.hpp"
#include "boris/simulation/simulation_types.hpp"

namespace boris {

// Correct magnetic and electric fields after the prediction passes.
// electron_pressure_gradient components are stored at the corresponding E locations.
inline CorrectionResult correct_fields(const PeriodicGrid& grid, const CorrectionInput& input,
                                       double dt, double eta, double nu) {
    if (!(dt > 0.0)) throw std::invalid_argument("timestep must be positive");
    const std::size_t count = grid.size();
    input.magnetic.validate_size(count, "magnetic field arrays must match grid size");
    input.electric_half.validate_size(count, "electric field arrays must match grid size");
    input.electron_pressure_gradient.validate_size(
        count, "electron pressure gradient arrays must match grid size");
    if (input.density.size() != count || input.bulk_velocity.size() != count) {
        throw std::invalid_argument("correction arrays must match grid size");
    }

    CorrectionResult result;
    result.magnetic = faraday(grid, input.magnetic, input.electric_half, dt);
    const YeeField curl_b = curl_magnetic_to_electric(grid, result.magnetic);
    const YeeField lap_curl_b = laplacian_electric_locations(grid, curl_b);
    result.electric = YeeField(count);
    const double dx = grid.spacing().x;
    for (int i = 0; i < grid.cells[0]; ++i) {
        const std::size_t cell = grid.index(i, 0, 0);
        const Vec3 ex_position{grid.origin.x + (i + 0.5) * dx, grid.origin.y, grid.origin.z};
        const Vec3 node_position{grid.origin.x + i * dx, grid.origin.y, grid.origin.z};
        const double n_ex = interpolate_cic_scalar(grid, input.density, ex_position, 0.0);
        const double n_node = input.density[cell];
        if (!(n_ex > 0.0 && n_node > 0.0)) {
            throw std::invalid_argument("density must be positive for correction");
        }
        const Vec3 u_ex = interpolate_cic_node_vector(grid, input.bulk_velocity, ex_position);
        const Vec3 u_node = input.bulk_velocity[cell];
        const Vec3 b_ex = interpolate_magnetic_cic(grid, result.magnetic, ex_position);
        const Vec3 b_node = interpolate_magnetic_cic(grid, result.magnetic, node_position);
        result.electric.x[cell] = -cross(u_ex, b_ex).x + curl_b.x[cell] / n_ex -
                                  input.electron_pressure_gradient.x[cell] / n_ex +
                                  eta * curl_b.x[cell] - nu * lap_curl_b.x[cell];
        result.electric.y[cell] = -cross(u_node, b_node).y + curl_b.y[cell] / n_node -
                                  input.electron_pressure_gradient.y[cell] / n_node +
                                  eta * curl_b.y[cell] - nu * lap_curl_b.y[cell];
        result.electric.z[cell] = -cross(u_node, b_node).z + curl_b.z[cell] / n_node -
                                  input.electron_pressure_gradient.z[cell] / n_node +
                                  eta * curl_b.z[cell] - nu * lap_curl_b.z[cell];
    }
    return result;
}

}  // namespace boris
