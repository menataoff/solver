#include "solvers/godunov.hpp"

#include "physics/physics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

GodunovSolver::GodunovSolver(Config config)
    : GodunovSolver(std::move(config), "godunov") {}

GodunovSolver::GodunovSolver(Config config, const char* expected_scheme)
    : Solver(std::move(config)) {
    if (this->config.solver.riemann_solver != "exact"
            || this->config.solver.solver != expected_scheme) {
        throw std::invalid_argument("Проверь method.solver и method.scheme");
    }

    if (this->config.grid.cfl > 1.0) {
        throw std::invalid_argument("CFL должен быть не больше 1");
    }
}

double GodunovSolver::stable_dt() const {
    double dt = 0;
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const auto state = to_primitive(grid.cell(i).c_state);
        if (!is_valid_state(state)) throw std::runtime_error("Некорректное состояние газа при расчете шага");
        const double speed = std::abs(state.velocity) + sound_speed(state);
        const double local_dt = grid.width(i) / speed;
        if (!std::isfinite(local_dt) || local_dt <= 0)
            throw std::runtime_error("Не удалось рассчитать шаг по CFL");
        dt = i == 0 ? local_dt : std::min(dt, local_dt);
    }
    return config.grid.cfl * dt;
}

Flux GodunovSolver::godunov_flux(PrimitiveState left, PrimitiveState right) {
    if (!is_valid_state(left) || !is_valid_state(right)) {
        throw std::runtime_error("Некорректное состояние газа на грани");
    }

    const auto solution = riemann.solve(
        left, right,
        config.solver.max_iterations_pressure,
        config.solver.epsilon_pressure);
    const auto state = riemann.sample(solution, 0.0);

    if (solution.vacuum && state.density == 0 && state.pressure == 0) {
        return {0, 0, 0};
    }

    if (!is_valid_state(state)) {
        throw std::runtime_error("Некорректное решение задачи Римана");
    }

    return physical_flux(state);
}

void GodunovSolver::compute_fluxes(double /*dt*/) {
    const std::size_t n = grid.size();

    for (std::size_t face = 0; face <= n; ++face) {
        const auto& ul = face == 0
            ? grid.left_ghost(0).c_state
            : grid.cell(face - 1).c_state;
        const auto& ur = face == n
            ? grid.right_ghost(0).c_state
            : grid.cell(face).c_state;

        const auto left = to_primitive(ul);
        const auto right = to_primitive(ur);
        grid.flux(face) = godunov_flux(left, right);
    }
}

void GodunovSolver::update_grid(double dt) {
    const std::size_t n = grid.size();
    compute_fluxes(dt);

    std::vector<ConservativeState> next(n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto& old = grid.cell(i).c_state;
        const auto& left = grid.flux(i);
        const auto& right = grid.flux(i + 1);
        const double factor = dt / grid.width(i);
        next[i] = {
            old.density - factor * (right.mass_flux - left.mass_flux),
            old.momentum - factor * (right.momentum_flux - left.momentum_flux),
            old.energy - factor * (right.energy_flux - left.energy_flux)
        };
        if (!is_valid_state(to_primitive(next[i])))
            throw std::runtime_error("Некорректное состояние газа после шага Годунова");
    }
    for (std::size_t i = 0; i < n; ++i) grid.cell(i).c_state = next[i];
}
