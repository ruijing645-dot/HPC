#pragma once

#include <vector>

#include "boris/core/grid_utils.hpp"
#include "boris/core/yee_field.hpp"

namespace boris {

struct CicPointWeight {
    std::size_t cell;
    double weight;
};

// Linear CIC weights for a periodic x lattice with the requested x offset.
inline std::vector<CicPointWeight> cic_weights_at(const PeriodicGrid& grid, Vec3 position,
                                                   double offset_x) {
    const Vec3 point = grid.wrap_position(position);
    const double gx = (point.x - grid.origin.x) / grid.spacing().x - offset_x;
    const int i0 = static_cast<int>(std::floor(gx));
    const double fx = gx - i0;
    return {{grid.index(i0, 0, 0), 1.0 - fx}, {grid.index(i0 + 1, 0, 0), fx}};
}

// Particle moments are deposited at x nodes.
inline std::vector<CicPointWeight> cic_node_weights(const PeriodicGrid& grid, Vec3 position) {
    return cic_weights_at(grid, position, 0.0);
}

inline std::vector<CicPointWeight> cic_weights(const PeriodicGrid& grid, Vec3 position) {
    return cic_node_weights(grid, position);
}

inline double interpolate_cic_scalar(const PeriodicGrid& grid,
                                     const std::vector<double>& values, Vec3 position,
                                     double offset_x) {
    if (values.size() != grid.size()) {
        throw std::invalid_argument("grid scalar count does not match grid size");
    }
    double result = 0.0;
    for (const CicPointWeight& item : cic_weights_at(grid, position, offset_x)) {
        result += values[item.cell] * item.weight;
    }
    return result;
}

inline Vec3 interpolate_cic_node_vector(const PeriodicGrid& grid,
                                        const std::vector<Vec3>& values, Vec3 position) {
    if (values.size() != grid.size()) {
        throw std::invalid_argument("grid vector count does not match grid size");
    }
    Vec3 result{};
    for (const CicPointWeight& item : cic_node_weights(grid, position)) {
        result = add(result, multiply(values[item.cell], item.weight));
    }
    return result;
}

inline Vec3 interpolate_cic(const PeriodicGrid& grid, const std::vector<Vec3>& values,
                            Vec3 position) {
    return interpolate_cic_node_vector(grid, values, position);
}

inline double interpolate_electric_component(const PeriodicGrid& grid, const YeeField& electric,
                                              int component, Vec3 position) {
    electric.validate_size(grid.size(), "electric field arrays must match grid size");
    if (component == 0) return interpolate_cic_scalar(grid, electric.x, position, 0.5);
    if (component == 1) return interpolate_cic_scalar(grid, electric.y, position, 0.0);
    if (component == 2) return interpolate_cic_scalar(grid, electric.z, position, 0.0);
    throw std::invalid_argument("electric component must be 0, 1, or 2");
}

inline double interpolate_magnetic_component(const PeriodicGrid& grid, const YeeField& magnetic,
                                               int component, Vec3 position) {
    magnetic.validate_size(grid.size(), "magnetic field arrays must match grid size");
    if (component == 0) return interpolate_cic_scalar(grid, magnetic.x, position, 0.0);
    if (component == 1) return interpolate_cic_scalar(grid, magnetic.y, position, 0.5);
    if (component == 2) return interpolate_cic_scalar(grid, magnetic.z, position, 0.5);
    throw std::invalid_argument("magnetic component must be 0, 1, or 2");
}

inline Vec3 interpolate_electric_cic(const PeriodicGrid& grid, const YeeField& electric,
                                     Vec3 position) {
    return {interpolate_electric_component(grid, electric, 0, position),
            interpolate_electric_component(grid, electric, 1, position),
            interpolate_electric_component(grid, electric, 2, position)};
}

inline Vec3 interpolate_magnetic_cic(const PeriodicGrid& grid, const YeeField& magnetic,
                                     Vec3 position) {
    return {interpolate_magnetic_component(grid, magnetic, 0, position),
            interpolate_magnetic_component(grid, magnetic, 1, position),
            interpolate_magnetic_component(grid, magnetic, 2, position)};
}

}  // namespace boris
