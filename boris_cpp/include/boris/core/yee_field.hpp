#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace boris {

// Components use separate arrays on a 1D3V periodic Yee grid:
// E: Ex=(i+1/2), Ey(i), Ez(i); B: Bx(i), By(i+1/2), Bz(i+1/2).
struct YeeField {
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> z;

    YeeField() = default;
    explicit YeeField(std::size_t count)
        : x(count, 0.0), y(count, 0.0), z(count, 0.0) {}

    std::size_t size() const { return x.size(); }

    void validate_size(std::size_t count, const char* message) const {
        if (x.size() != count || y.size() != count || z.size() != count) {
            throw std::invalid_argument(message);
        }
    }
};

}  // namespace boris
