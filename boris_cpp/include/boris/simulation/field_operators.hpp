#pragma once

#include <stdexcept>
#include <vector>

#include "boris/core/grid_utils.hpp"
#include "boris/core/yee_field.hpp"

namespace boris {

// 1D Yee curl(E) on B locations: curl(E)=(0,-dEz/dx,dEy/dx).
inline YeeField curl_electric_to_magnetic(const PeriodicGrid& grid, const YeeField& electric) {
    electric.validate_size(grid.size(), "electric field arrays must match grid size");
    const double dx = grid.spacing().x;
    YeeField result(grid.size());
    for (int i = 0; i < grid.cells[0]; ++i) {
        const std::size_t c = grid.index(i, 0, 0);
        const std::size_t next = grid.index(i + 1, 0, 0);
        result.x[c] = 0.0;
        result.y[c] = -(electric.z[next] - electric.z[c]) / dx;
        result.z[c] = (electric.y[next] - electric.y[c]) / dx;
    }
    return result;
}

// 1D Yee curl(B) on E locations: curl(B)=(0,-dBz/dx,dBy/dx).
inline YeeField curl_magnetic_to_electric(const PeriodicGrid& grid, const YeeField& magnetic) {
    magnetic.validate_size(grid.size(), "magnetic field arrays must match grid size");
    const double dx = grid.spacing().x;
    YeeField result(grid.size());
    for (int i = 0; i < grid.cells[0]; ++i) {
        const std::size_t c = grid.index(i, 0, 0);
        const std::size_t previous = grid.index(i - 1, 0, 0);
        result.x[c] = 0.0;
        result.y[c] = -(magnetic.z[c] - magnetic.z[previous]) / dx;
        result.z[c] = (magnetic.y[c] - magnetic.y[previous]) / dx;
    }
    return result;
}

// Centered second derivative on each component's own periodic Yee sub-lattice.
inline YeeField laplacian_electric_locations(const PeriodicGrid& grid, const YeeField& field) {
    field.validate_size(grid.size(), "field arrays must match grid size");
    const double dx2 = grid.spacing().x * grid.spacing().x;
    YeeField result(grid.size());
    for (int i = 0; i < grid.cells[0]; ++i) {
        const std::size_t c = grid.index(i, 0, 0);
        const std::size_t next = grid.index(i + 1, 0, 0);
        const std::size_t previous = grid.index(i - 1, 0, 0);
        result.x[c] = (field.x[next] - 2.0 * field.x[c] + field.x[previous]) / dx2;
        result.y[c] = (field.y[next] - 2.0 * field.y[c] + field.y[previous]) / dx2;
        result.z[c] = (field.z[next] - 2.0 * field.z[c] + field.z[previous]) / dx2;
    }
    return result;
}

// Gradient of a node-centered scalar evaluated at E locations. Only d/dx is
// nonzero; Ex lives at half cells while Ey and Ez live at nodes.
inline YeeField gradient_nodes_to_electric(const PeriodicGrid& grid,
                                           const std::vector<double>& field) {
    if (field.size() != grid.size()) {
        throw std::invalid_argument("node scalar count does not match grid size");
    }
    YeeField result(grid.size());
    for (int i = 0; i < grid.cells[0]; ++i) {
        const std::size_t c = grid.index(i, 0, 0);
        const std::size_t next = grid.index(i + 1, 0, 0);
        result.x[c] = (field[next] - field[c]) / grid.spacing().x;
        result.y[c] = 0.0;
        result.z[c] = 0.0;
    }
    return result;
}

}  // namespace boris
