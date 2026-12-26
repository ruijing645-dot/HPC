#pragma once

#include <array>
#include <stdexcept>
#include <vector>

#include "boris/core/boundary.hpp"
#include "boris/core/vector.hpp"

namespace boris {

// Periodic, uniform 1-D geometry for a 1D3V Yee grid. Individual field
// components use their own staggered offsets; this class stores only geometry.
struct YeeGrid {
    Vec3 origin;
    Vec3 extent;
    std::array<int, 3> cells;

    YeeGrid(Vec3 grid_origin, Vec3 grid_extent, std::array<int, 3> grid_cells)
        : origin(grid_origin), extent(grid_extent), cells(grid_cells) {
        if (!(extent.x > 0.0) || cells[0] <= 0) {
            throw std::invalid_argument("1-D grid x extent and cell count must be positive");
        }
        cells[1] = 1;
        cells[2] = 1;
    }

    std::size_t size() const {
        return static_cast<std::size_t>(cells[0]);
    }

    Vec3 spacing() const {
        return {extent.x / cells[0], 0.0, 0.0};
    }

    int wrap_index(int index, int count) const {
        int result = index % count;
        return result < 0 ? result + count : result;
    }

    std::size_t index(int i, int j, int k) const {
        const int wi = wrap_index(i, cells[0]);
        (void)j;
        (void)k;
        return static_cast<std::size_t>(wi);
    }

    Vec3 wrap_position(Vec3 position) const {
        position.x = boris::wrap_coordinate(position.x, origin.x, extent.x);
        return position;
    }
};

using PeriodicGrid = YeeGrid;

}  // namespace boris
