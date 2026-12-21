#pragma once

#include <array>
#include <cstddef>

namespace reconstruction {

enum class CellFace { Left, Right };

inline double stencil_face_value(const std::array<double, 5>& averages,
                                 std::size_t stencil_start, CellFace face) {
    // Коэффициенты умножены на 6. Строки соответствуют S0, S1 и S2.
    static constexpr std::array<std::array<double, 3>, 3> left_coefficients{{
        {-1.0, 5.0, 2.0},
        {2.0, 5.0, -1.0},
        {11.0, -7.0, 2.0},
    }};
    static constexpr std::array<std::array<double, 3>, 3> right_coefficients{{
        {2.0, -7.0, 11.0},
        {-1.0, 5.0, 2.0},
        {2.0, 5.0, -1.0},
    }};

    const auto& coefficients = face == CellFace::Left
        ? left_coefficients[stencil_start]
        : right_coefficients[stencil_start];
    const double center = averages[2];
    return center + (coefficients[0] * (averages[stencil_start] - center)
                   + coefficients[1] * (averages[stencil_start + 1] - center)
                   + coefficients[2] * (averages[stencil_start + 2] - center)) / 6.0;
}

} // namespace reconstruction
