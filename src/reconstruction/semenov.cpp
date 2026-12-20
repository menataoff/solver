#include "reconstruction/semenov.hpp"
#include "reconstruction/minmod.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace reconstruction {

std::vector<double> semenov_sequential_increments(
    const std::vector<double>& averages,
    bool periodic) {
    if (averages.size() < 3) {
        throw std::invalid_argument("Только фиктивные ячейки");
    }

    const std::size_t n = averages.size() - 2;
    std::vector<double> increments(n);

    // Стартовое приближение minmod для всех ячеек.
    for (std::size_t i = 0; i < n; ++i) {
        const double left_difference = averages[i + 1] - averages[i];
        const double right_difference = averages[i + 2] - averages[i + 1];
        increments[i] = minmod(left_difference, right_difference);
    }

    // Последовательный проход слева направо с обновлением на месте.
    for (std::size_t i = 0; i < n; ++i) {
        if (increments[i] == 0.0) {
            continue;
        }

        double left_increment = 0.0;
        if (i > 0) {
            left_increment = increments[i - 1];
        } else if (periodic) {
            left_increment = increments.back();
        }

        double right_increment = 0.0;
        if (i + 1 < n) {
            right_increment = increments[i + 1];
        } else if (periodic) {
            right_increment = increments.front();
        }

        const double left_budget =
            2.0 * std::abs(averages[i + 1] - averages[i]) - std::abs(left_increment);
        const double right_budget =
            2.0 * std::abs(averages[i + 2] - averages[i + 1]) - std::abs(right_increment);
        const double magnitude = std::min(left_budget, right_budget);
        increments[i] = std::copysign(magnitude, increments[i]);
    }

    return increments;
}

} // namespace reconstruction