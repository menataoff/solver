#include "solvers/godunov.hpp"

#include "physics/physics.hpp"
#include "riemann_solver/numerical_flux.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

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
    double cfl = config.grid.cfl;
    // Без предиктора ограничиваем шаг при линейной реконструкции.
    if (config.solver.solver == "kolgan") cfl = std::min(cfl, 0.5);
    return cfl * dt;
}

Flux GodunovSolver::face_flux(PrimitiveState left, PrimitiveState right) const {
    if (!is_valid_state(left) || !is_valid_state(right)) {
        throw std::runtime_error("Некорректное состояние газа на грани");
    }

    return numerical_flux(left, right, config.solver);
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
        grid.flux(face) = face_flux(left, right);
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
        next[i] = balance(old, left, right, dt / grid.width(i));
        if (next[i].density <= 0 || !is_valid_state(to_primitive(next[i])))
            throw std::runtime_error("Некорректное состояние газа после обновления сетки");
    }
    for (std::size_t i = 0; i < n; ++i) grid.cell(i).c_state = next[i];
}
