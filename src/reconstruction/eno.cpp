#include "reconstruction/eno.hpp"

#include <array>
#include <cmath>
#include <cstddef>

namespace reconstruction {

namespace {

double second_difference(const std::array<double, 5>& averages, std::size_t first) {
    const double left = averages[first + 1] - averages[first];
    const double right = averages[first + 2] - averages[first + 1];
    return right - left;
}

} // namespace

// CHECK: ENO3_RECON
double eno3(const std::array<double, 5>& averages, CellFace face,
            std::array<double, 3>* weights) {
    const double left_difference = averages[2] - averages[1];
    const double right_difference = averages[3] - averages[2];

    // Сначала расширяем шаблон от одной ячейки до двух, затем до трёх.
    std::size_t stencil_start = 2;
    if (std::abs(left_difference) < std::abs(right_difference)) {
        --stencil_start;
    }
    if (std::abs(second_difference(averages, stencil_start - 1))
        < std::abs(second_difference(averages, stencil_start))) {
        --stencil_start;
    }

    if (weights) {
        weights->fill(0.0);
        (*weights)[stencil_start] = 1.0;
    }
    return stencil_face_value(averages, stencil_start, face);
}

} // namespace reconstruction
