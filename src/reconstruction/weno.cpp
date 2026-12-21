#include "reconstruction/weno.hpp"

#include <array>
#include <cstddef>

namespace reconstruction {

namespace {

double square(double value) {
    return value * value;
}

} // namespace

// CHECK: WENO5_WEIGHTS
double weno5(const std::array<double, 5>& averages, CellFace face,
             std::array<double, 3>* weights) {
    constexpr double epsilon = 1e-6;
    constexpr std::array<double, 3> left_weights{0.3, 0.6, 0.1};
    constexpr std::array<double, 3> right_weights{0.1, 0.6, 0.3};
    const auto& linear_weights = face == CellFace::Left ? left_weights : right_weights;

    const double delta0 = averages[1] - averages[0];
    const double delta1 = averages[2] - averages[1];
    const double delta2 = averages[3] - averages[2];
    const double delta3 = averages[4] - averages[3];
    const std::array<double, 3> beta{
        13.0 / 12.0 * square(delta1 - delta0) + 0.25 * square(3.0 * delta1 - delta0),
        13.0 / 12.0 * square(delta2 - delta1) + 0.25 * square(delta1 + delta2),
        13.0 / 12.0 * square(delta3 - delta2) + 0.25 * square(delta3 - 3.0 * delta2),
    };

    std::array<double, 3> alpha{};
    double weight_sum = 0.0;
    for (std::size_t stencil = 0; stencil < alpha.size(); ++stencil) {
        alpha[stencil] = linear_weights[stencil] / square(epsilon + beta[stencil]);
        weight_sum += alpha[stencil];
    }

    const double center = averages[2];
    double weighted_increment = 0.0;
    for (std::size_t stencil = 0; stencil < alpha.size(); ++stencil) {
        const double omega = alpha[stencil] / weight_sum;
        if (weights) (*weights)[stencil] = omega;
        weighted_increment += omega * (stencil_face_value(averages, stencil, face) - center);
    }
    return center + weighted_increment;
}

} // namespace reconstruction
