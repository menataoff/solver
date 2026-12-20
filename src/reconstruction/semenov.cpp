#include "reconstruction/semenov.hpp"
#include "reconstruction/minmod.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace reconstruction {

static std::vector<double> minmod_increments(const std::vector<double>& averages) {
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

    return increments;
}

static double increment_limit(
    const std::vector<double>& averages,
    const std::vector<double>& increments,
    std::size_t i,
    bool periodic) {
    if (increments[i] == 0.0) {
        return 0.0;
    }

    const std::size_t n = increments.size();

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
    return std::copysign(magnitude, increments[i]);
}

std::vector<double> semenov_sequential_increments(
    const std::vector<double>& averages,
    bool periodic) {
    auto increments = minmod_increments(averages);

    // Последовательный проход слева направо с обновлением на месте.
    for (std::size_t i = 0; i < increments.size(); ++i) {
        increments[i] = increment_limit(averages, increments, i, periodic);
    }

    return increments;
}

std::vector<double> semenov_simultaneous_increments(
    const std::vector<double>& averages,
    bool periodic) {
    auto increments = minmod_increments(averages);
    std::vector<double> next(increments.size());

    constexpr int max_iterations = 64;
    constexpr double relative_tolerance = 1e-12;

    for (int iteration = 0; iteration < max_iterations; ++iteration) {
        bool converged = true;

        for (std::size_t i = 0; i < increments.size(); ++i) {
            const double current = increments[i];
            const double target = increment_limit(averages, increments, i, periodic);

            next[i] = current + 0.5 * (target - current);
            if (std::abs(next[i] - current) > relative_tolerance * std::abs(target)) {
                converged = false;
            }
        }

        increments.swap(next);
        if (converged) {
            break;
        }
    }

    return increments;
}

using ScalarReconstruction = std::vector<double> (*)(const std::vector<double>&, bool);

static std::vector<PrimitiveState> reconstruct_components(
    const std::vector<PrimitiveState>& centers,
    bool periodic,
    ScalarReconstruction reconstruct_scalar) {
    std::vector<double> density(centers.size());
    std::vector<double> velocity(centers.size());
    std::vector<double> pressure(centers.size());

    for (std::size_t i = 0; i < centers.size(); ++i) {
        density[i] = centers[i].density;
        velocity[i] = centers[i].velocity;
        pressure[i] = centers[i].pressure;
    }

    const auto density_increments = reconstruct_scalar(density, periodic);
    const auto velocity_increments = reconstruct_scalar(velocity, periodic);
    const auto pressure_increments = reconstruct_scalar(pressure, periodic);

    std::vector<PrimitiveState> increments(density_increments.size());
    for (std::size_t i = 0; i < increments.size(); ++i) {
        increments[i] = {
            density_increments[i], velocity_increments[i], pressure_increments[i]
        };
    }

    return increments;
}

std::vector<PrimitiveState> semenov_sequential_increments(
    const std::vector<PrimitiveState>& centers,
    bool periodic) {
    return reconstruct_components(centers, periodic, semenov_sequential_increments);
}

std::vector<PrimitiveState> semenov_simultaneous_increments(
    const std::vector<PrimitiveState>& centers,
    bool periodic) {
    return reconstruct_components(centers, periodic, semenov_simultaneous_increments);
}

} // namespace reconstruction
