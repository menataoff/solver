#include "reconstruction/semenov.hpp"
#include "reconstruction/minmod.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace reconstruction {

void SemenovPasses::record(std::size_t passes) {
    total += passes;
    maximum = std::max(maximum, passes);
}

static std::vector<double> initial_increments(const std::vector<double>& averages,
                                              SemenovStart start) {
    if (averages.size() < 3) {
        throw std::invalid_argument("Только фиктивные ячейки");
    }

    const std::size_t n = averages.size() - 2;
    std::vector<double> increments(n);

    if (start == SemenovStart::Zero) {
        return increments;
    }

    for (std::size_t i = 0; i < n; ++i) {
        const double left_difference = averages[i + 1] - averages[i];
        const double right_difference = averages[i + 2] - averages[i + 1];
        const double minmod_slope = minmod(left_difference, right_difference);
        increments[i] = minmod_slope;
        if (start == SemenovStart::VanLeer && minmod_slope != 0.0) {
            const double larger = std::max(std::abs(left_difference), std::abs(right_difference));
            const double ratio = std::abs(minmod_slope) / larger;
            increments[i] = minmod_slope * (2.0 / (1.0 + ratio));
        }
    }

    return increments;
}

static std::vector<double> admissible_scales(const std::vector<double>& averages,
                                            const std::vector<double>& increments,
                                            bool periodic) {
    const std::size_t n = increments.size();
    std::vector<double> scales(n, 1.0);
    for (std::size_t face = periodic ? 0 : 1; face < n; ++face) {
        const std::size_t left = face == 0 ? n - 1 : face - 1;
        const std::size_t right = face;
        const double budget = 2.0 * std::abs(averages[face + 1] - averages[face]);
        const double used = std::abs(increments[left]) + std::abs(increments[right]);
        if (used > budget) {
            const double scale = budget / used;
            scales[left] = std::min(scales[left], scale);
            scales[right] = std::min(scales[right], scale);
        }
    }
    return scales;
}

static double increment_limit(
    const std::vector<double>& averages,
    const std::vector<double>& increments,
    std::size_t i,
    bool periodic) {
    const double left_difference = averages[i + 1] - averages[i];
    const double right_difference = averages[i + 2] - averages[i + 1];
    if (minmod(left_difference, right_difference) == 0.0) {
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

    const double left_budget = 2.0 * std::abs(left_difference) - std::abs(left_increment);
    const double right_budget = 2.0 * std::abs(right_difference) - std::abs(right_increment);
    const double magnitude = std::max(0.0, std::min(left_budget, right_budget));
    return std::copysign(magnitude, right_difference);
}

// CHECK: SEMENOV_LIMIT
std::vector<double> semenov_sequential_increments(
    const std::vector<double>& averages,
    bool periodic,
    SemenovStart start,
    SemenovPasses* statistics) {
    auto increments = initial_increments(averages, start);
    std::size_t passes = 1;
    if (start == SemenovStart::VanLeer) {
        const auto scales = admissible_scales(averages, increments, periodic);
        // По §15б.7 первый проход исправляет недопустимый старт, второй даёт предел.
        if (std::any_of(scales.begin(), scales.end(), [](double scale) { return scale < 1.0; })) {
            passes = 2;
        }
    }

    for (std::size_t pass = 0; pass < passes; ++pass) {
        for (std::size_t i = 0; i < increments.size(); ++i) {
            increments[i] = increment_limit(averages, increments, i, periodic);
        }
    }

    if (statistics) statistics->record(passes);
    return increments;
}

std::vector<double> semenov_simultaneous_increments(
    const std::vector<double>& averages,
    bool periodic,
    SemenovStart start,
    SemenovPasses* statistics) {
    auto increments = initial_increments(averages, start);
    if (start == SemenovStart::VanLeer) {
        // Сначала ограничиваем недопустимые наклоны ван Лира одновременно.
        const auto scales = admissible_scales(averages, increments, periodic);
        for (std::size_t i = 0; i < increments.size(); ++i) {
            increments[i] *= scales[i];
        }
    }

    std::vector<double> next(increments.size());

    constexpr std::size_t max_iterations = 64;
    constexpr double relative_tolerance = 1e-12;

    std::size_t passes = 0;
    while (passes < max_iterations) {
        ++passes;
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

    if (statistics) statistics->record(passes);
    return increments;
}

using ScalarReconstruction = std::vector<double> (*)(const std::vector<double>&, bool,
                                                       SemenovStart, SemenovPasses*);

static std::vector<PrimitiveState> reconstruct_components(
    const std::vector<PrimitiveState>& centers,
    bool periodic,
    SemenovStart start,
    SemenovPasses* statistics,
    ScalarReconstruction reconstruct_scalar) {
    std::vector<double> density(centers.size());
    std::vector<double> velocity(centers.size());
    std::vector<double> pressure(centers.size());

    for (std::size_t i = 0; i < centers.size(); ++i) {
        density[i] = centers[i].density;
        velocity[i] = centers[i].velocity;
        pressure[i] = centers[i].pressure;
    }

    const auto density_increments = reconstruct_scalar(density, periodic, start, statistics);
    const auto velocity_increments = reconstruct_scalar(velocity, periodic, start, statistics);
    const auto pressure_increments = reconstruct_scalar(pressure, periodic, start, statistics);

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
    bool periodic,
    SemenovStart start,
    SemenovPasses* statistics) {
    return reconstruct_components(centers, periodic, start, statistics, semenov_sequential_increments);
}

std::vector<PrimitiveState> semenov_simultaneous_increments(
    const std::vector<PrimitiveState>& centers,
    bool periodic,
    SemenovStart start,
    SemenovPasses* statistics) {
    return reconstruct_components(centers, periodic, start, statistics, semenov_simultaneous_increments);
}

} // namespace reconstruction
