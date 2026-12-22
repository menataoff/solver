#include "solvers/maccormack.hpp"
#include "physics/physics.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include <stdexcept>

double MacCormackSolver::stable_dt() const {
    double speed = std::abs(config.solver.speed);
    if (!config.problem.linear()) {
        for (std::size_t i = 0; i < grid.size(); ++i) {
            const auto& state = grid.cell(i).c_state;
            if (config.problem.scalar()) {
                // у Хопфа скорость характеристики равна самому q
                speed = std::max(speed, std::abs(state.density));
            } else {
                const auto gas = to_primitive(state);
                speed = std::max(speed, std::abs(gas.velocity) + sound_speed(gas));
            }
        }
    }
    if (speed == 0) return config.output.sample_time - current_time();
    return config.grid.cfl * grid.width(0) / speed;
}

Flux MacCormackSolver::flux(const ConservativeState& state) const {
    const double q = state.density;
    if (config.problem.linear()) return {config.solver.speed * q, 0, 0};
    if (config.problem.model == "hopf") return {0.5 * q * q, 0, 0};
    return physical_flux(to_primitive(state));
}

void MacCormackSolver::compute_fluxes(bool forward) {
    // разность вперёд берёт поток из ячейки справа от грани, назад — слева
    for (std::size_t i = 0; i < grid.size(); ++i)
        grid.flux(forward ? i : i + 1) = flux(grid.cell(i).c_state);

    if (forward) grid.flux(grid.size()) = flux(grid.right_ghost(0).c_state);
    else grid.flux(0) = flux(grid.left_ghost(0).c_state);
}

void MacCormackSolver::predictor(double dt) {
    compute_fluxes(forward);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        auto& state = grid.cell(i).c_state;
        state = balance(state, grid.flux(i), grid.flux(i + 1), dt / grid.width(i));
        if (config.problem.scalar()) continue;
        if (state.density <= 0 || !std::isfinite(state.density))
            throw std::runtime_error("Мак-Кормак: недопустимая плотность в предикторе");

        // давление на промежуточном слое может стать отрицательным ещё до поправки вязкости
        if (!stats.negative_predictor && to_primitive(state).pressure < 0) {
            std::clog << "Мак-Кормак: отрицательное давление в предикторе, t=" << current_time()
                      << ", ячейка " << i << ", p*=" << to_primitive(state).pressure << '\n';
            stats.negative_predictor = true;
        }
    }
}

void MacCormackSolver::corrector(const Grid& old, double dt) {
    compute_fluxes(!forward);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const auto& initial = old.cell(i).c_state;
        auto& state = grid.cell(i).c_state;
        const auto corrected = balance(state, grid.flux(i), grid.flux(i + 1), dt / grid.width(i));
        state.density = 0.5 * (initial.density + corrected.density);
        state.momentum = 0.5 * (initial.momentum + corrected.momentum);
        state.energy = 0.5 * (initial.energy + corrected.energy);
    }
}

// CHECK: MACCORMACK_VISC
void MacCormackSolver::apply_viscosity(const Grid& old) {
    const auto n = old.size();
    std::vector<double> sensor(n + 2);
    auto pressure = [](const Cell& cell) { return to_primitive(cell.c_state).pressure; };
    for (std::size_t i = 0; i < n; ++i) {
        const double left = pressure(i == 0 ? old.left_ghost(0) : old.cell(i - 1));
        const double p = pressure(old.cell(i));
        const double right = pressure(i + 1 == n ? old.right_ghost(0) : old.cell(i + 1));
        sensor[i + 1] = std::abs(right - 2*p + left) / (right + 2*p + left);
    }

    // на общей грани одна и та же поправка входит в соседние ячейки с разными знаками
    const bool periodic = config.boundary.left.type == BoundaryType::Periodic;
    sensor[0] = periodic ? sensor[n] : sensor[1];
    sensor[n + 1] = periodic ? sensor[1] : sensor[n];
    for (std::size_t i = 0; i <= n; ++i) {
        const auto& left = (i == 0 ? old.left_ghost(0) : old.cell(i - 1)).c_state;
        const auto& right = (i == n ? old.right_ghost(0) : old.cell(i)).c_state;
        const double eps = std::min(config.solver.kappa * std::max(sensor[i], sensor[i + 1]), 0.25);
        const ConservativeState d = {eps * (right.density - left.density),
                                     eps * (right.momentum - left.momentum),
                                     eps * (right.energy - left.energy)};
        if (i > 0) {
            auto& cell = grid.cell(i - 1).c_state;
            cell.density += d.density;
            cell.momentum += d.momentum;
            cell.energy += d.energy;
        }
        if (i < n) {
            auto& cell = grid.cell(i).c_state;
            cell.density -= d.density;
            cell.momentum -= d.momentum;
            cell.energy -= d.energy;
        }
    }
}

// CHECK: MACCORMACK_STEP
void MacCormackSolver::update_grid(double dt) {
    const Grid old = grid;
    predictor(dt);
    apply_boundary();
    corrector(old, dt);
    if (!config.problem.scalar() && config.solver.kappa > 0) apply_viscosity(old);

    for (std::size_t i = 0; i < grid.size(); ++i) {
        const auto& state = grid.cell(i).c_state;
        if (!std::isfinite(state.density))
            throw std::runtime_error("Мак-Кормак: бесконечное значение после корректора");
        if (!config.problem.scalar() && (state.density <= 0 || !is_valid_state(to_primitive(state))))
            throw std::runtime_error("Мак-Кормак: недопустимое состояние после корректора");
    }
    if (config.solver.alternate) forward = !forward;
}
