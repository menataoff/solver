#include "solvers/linear.hpp"
#include "reconstruction/semenov.hpp"
#include "schemes/linear_schemes.hpp"

#include <cmath>
#include <chrono>
#include <cstddef>
#include <vector>

double LinearSolver::stable_dt() const {
    const double speed = std::abs(config.solver.speed);
    if (speed == 0) return config.output.sample_time - current_time();
    return config.grid.cfl * grid.width(0) / speed;
}

void LinearSolver::update_grid(double dt) {
    const double speed = config.solver.speed;
    if (speed == 0) return;
    const auto& scheme = config.solver.solver;
    const double c = std::abs(speed) * dt / grid.width(0); //мб лишнее
    const int direction = speed > 0 ? 1 : -1;
    const bool wide = needs_second_layer(scheme);
    const bool use_semenov = config.solver.semenov();
    const bool periodic = config.boundary.left.type == BoundaryType::Periodic;
    const auto n = static_cast<std::ptrdiff_t>(grid.size());

    // Для скалярной задачи используем только первую компоненту состояния и потока.
    auto q = [&](std::ptrdiff_t i) {
        if (i < 0) return grid.left_ghost(-i - 1).c_state.density;
        if (i >= n) return grid.right_ghost(i - n).c_state.density;
        return grid.cell(i).c_state.density;
    };

    std::vector<double> increments;
    if (use_semenov) {
        std::vector<double> averages;
        averages.reserve(grid.size() + 2);
        for (std::ptrdiff_t cell = -1; cell <= n; ++cell) {
            averages.push_back(q(cell));
        }
        const auto start = config.solver.semenov_start;
        const auto begin = std::chrono::steady_clock::now();
        if (config.solver.reconstruction == "semenov_simultaneous") {
            increments = reconstruction::semenov_simultaneous_increments(averages, periodic, start, &semenov_passes);
        } else {
            increments = reconstruction::semenov_sequential_increments(averages, periodic, start, &semenov_passes);
        }
        stats.recon_s += std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    }

    for (std::ptrdiff_t face = 0; face <= n; ++face) {
        const auto up = speed > 0 ? face - 1 : face;
        if (use_semenov) {
            double slope = 0.0;
            if (up >= 0 && up < n) {
                slope = increments[up];
            } else if (periodic) {
                slope = up < 0 ? increments.back() : increments.front();
            }
            grid.flux(face).mass_flux = direction * linear_flux_with_slope(q(up), direction * slope, c);
        } else {
            const double far = wide ? q(up - direction) : 0;
            grid.flux(face).mass_flux = direction * linear_flux(far, q(up), q(up + direction), c, scheme);
        }
    }
    for (std::size_t i = 0; i < grid.size(); ++i)
        grid.cell(i).c_state.density += grid.flux(i).mass_flux - grid.flux(i + 1).mass_flux;
}
