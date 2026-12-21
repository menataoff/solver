#include "reconstruction/eno.hpp"

#include <array>
#include <cmath>
#include <cstddef>

namespace reconstruction {

namespace {

// Коэффициенты формул на гранях умножены на 6. Строки соответствуют S0, S1 и S2.
constexpr std::array<std::array<double, 3>, 3> left_coefficients{{
    {-1.0, 5.0, 2.0},
    {2.0, 5.0, -1.0},
    {11.0, -7.0, 2.0},
}};

constexpr std::array<std::array<double, 3>, 3> right_coefficients{{
    {2.0, -7.0, 11.0},
    {-1.0, 5.0, 2.0},
    {2.0, 5.0, -1.0},
}};

double second_difference(const std::array<double, 5>& averages, std::size_t first) {
    const double left = averages[first + 1] - averages[first];
    const double right = averages[first + 2] - averages[first + 1];
    return right - left;
}

} // namespace

// CHECK: ENO3_RECON
double eno3(const std::array<double, 5>& averages, CellFace face) {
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

    const auto& coefficients = face == CellFace::Left
        ? left_coefficients[stencil_start]
        : right_coefficients[stencil_start];
    const double center = averages[2];
    return center + (coefficients[0] * (averages[stencil_start] - center)
                   + coefficients[1] * (averages[stencil_start + 1] - center)
                   + coefficients[2] * (averages[stencil_start + 2] - center)) / 6.0;
}

} // namespace reconstruction
