#include "solvers/maccormack_2d.hpp"
#include "physics/physics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

MacCormackSolver2D::MacCormackSolver2D(Config input)
    : Solver2D(std::move(input)),
      c(std::abs(config.cavity.lid_velocity) / config.cavity.mach),
      predicted(grid) {
    if (grid.size_x() < 3 || grid.size_y() < 3 || !std::isfinite(c) || c <= 0)
        throw std::invalid_argument("Скорость звука или сетка неверно заданы");
}

PrimitiveState2D MacCormackSolver2D::node_solution(std::size_t i, std::size_t j) const {
    return to_isothermal(grid.node(i, j), c);
}

// CHECK: CFL_2D
double MacCormackSolver2D::stable_dt() const {
    const double dx = grid.dx();
    const double dy = grid.dy();
    const double acoustic = c * std::hypot(1 / dx, 1 / dy); //корнь из суммы квадратов
    double rate = 0;
    for (std::size_t j = 0; j < grid.size_y(); ++j) {
        for (std::size_t i = 0; i < grid.size_x(); ++i) {
            const auto state = node_solution(i, j);
            const double transport = std::abs(state.velocity_x) / dx + std::abs(state.velocity_y) / dy;
            rate = std::max(rate, transport + acoustic);
        }
    }
    // сеточное число Рейнольдса по меньшему шагу и скорости крышки
    const double re = config.cavity.reynolds * std::min(dx, dy) / config.domain.length_x;
    return config.grid.cfl / ((1 + 2 / re) * rate);
}

void MacCormackSolver2D::update_grid(double dt) {
    if (config.solver.use_rk3) {
        rk3_stage(grid, predicted, dt, 0);
        rk3_stage(predicted, next, dt, 0.75);
        rk3_stage(next, predicted, dt, 1.0 / 3);
        std::swap(predicted, next);
        return;
    }
    predictor(dt);
    corrector(dt);
}

ConservativeState2D MacCormackSolver2D::update_node(const Grid2D& layer, std::size_t i, std::size_t j,
                                                   double dt, bool forward) const {
    // forward = true  беркм разности с соседями справа и сверху false слева и снизу
    const auto x = forward ? i : i - 1;
    const auto y = forward ? j : j - 1;
    

    //реализация уголка
    const auto left = isothermal_flux_x(to_isothermal(layer.node(x, j), c));
    const auto right = isothermal_flux_x(to_isothermal(layer.node(x + 1, j), c));
    const auto bottom = isothermal_flux_y(to_isothermal(layer.node(i, y), c));
    const auto top = isothermal_flux_y(to_isothermal(layer.node(i, y + 1), c));
    const auto source = isothermal_sources(layer, i, j);

    return balance(layer.node(i, j), left, right, bottom, top, dt, grid.dx(), grid.dy(), source);
}

void MacCormackSolver2D::rk3_stage(const Grid2D& layer, Grid2D& result, double dt, double weight) const {
    for (std::size_t j = 1; j + 1 < grid.size_y(); ++j) {
        for (std::size_t i = 1; i + 1 < grid.size_x(); ++i) {
            // усредняем прямую и обратную разности на одном слое, отсюда 2dx и 2dy
            const auto left = isothermal_flux_x(to_isothermal(layer.node(i - 1, j), c));
            const auto right = isothermal_flux_x(to_isothermal(layer.node(i + 1, j), c));
            const auto bottom = isothermal_flux_y(to_isothermal(layer.node(i, j - 1), c));
            const auto top = isothermal_flux_y(to_isothermal(layer.node(i, j + 1), c));
            const auto source = isothermal_sources(layer, i, j);
            auto state = balance(layer.node(i, j), left, right, bottom, top, dt, 2 * grid.dx(), 2 * grid.dy(), source);

            // weight — доля исходного слоя в смеси на этой стадии
            const auto& old = grid.node(i, j);
            state.density = weight * old.density + (1 - weight) * state.density;
            state.momentum_x = weight * old.momentum_x + (1 - weight) * state.momentum_x;
            state.momentum_y = weight * old.momentum_y + (1 - weight) * state.momentum_y;
            if (state.density <= 0 || !is_valid_state(to_isothermal(state, c))) throw RetryStep{};
            result.node(i, j) = state;
        }
    }
    apply_boundary(layer, result, dt, weight);
}

void MacCormackSolver2D::predictor(double dt) {
    // на каждом новом шаге меняем направление разностей чтобы устранит ассиметриюю
    const bool forward = step % 2 == 0;
    for (std::size_t j = 1; j + 1 < grid.size_y(); ++j) {
        for (std::size_t i = 1; i + 1 < grid.size_x(); ++i) {
            const auto state = update_node(grid, i, j, dt, forward);
            if (state.density <= 0 || !is_valid_state(to_isothermal(state, c))) throw RetryStep{};
            predicted.node(i, j) = state;
        }
    }
    apply_boundary(grid, predicted, dt, 0);
}

void MacCormackSolver2D::corrector(double dt) {
    // в корректоре разности направлены противоположно предиктору
    const bool forward = step % 2 == 1;
    for (std::size_t j = 1; j + 1 < grid.size_y(); ++j) {
        for (std::size_t i = 1; i + 1 < grid.size_x(); ++i) {
            auto state = update_node(predicted, i, j, dt, forward);
            const auto& old = grid.node(i, j);

            // усредняем плотность и импульсы с исходным слоем
            state.density = 0.5 * (old.density + state.density);
            state.momentum_x = 0.5 * (old.momentum_x + state.momentum_x);
            state.momentum_y = 0.5 * (old.momentum_y + state.momentum_y);

            if (state.density <= 0 || !is_valid_state(to_isothermal(state, c))) throw RetryStep{};
            next.node(i, j) = state;
        }
    }
    apply_boundary(predicted, next, dt, 0.5);
}

void MacCormackSolver2D::apply_boundary(const Grid2D& layer, Grid2D& result, double dt, double weight) const {
    const auto right = grid.size_x() - 1;
    const auto top = grid.size_y() - 1;
    const double u = config.cavity.lid_velocity;

    auto wall = [&](std::size_t i, std::size_t j, double divergence, double velocity) {
        double rho = layer.node(i, j).density - dt * divergence;
        if (weight > 0) rho = weight * grid.node(i, j).density + (1 - weight) * rho;
        if (!std::isfinite(rho) || rho <= 0) throw RetryStep{};
        result.node(i, j) = {rho, rho * velocity, 0, 0};
    };

    // на стенке нормальный импульс равен нулю, производную берём внутрь области
    for (std::size_t j = 0; j < top; ++j) {
        const double left = (4 * layer.node(1, j).momentum_x - layer.node(2, j).momentum_x) / (2 * grid.dx());
        const double end = (layer.node(right-2, j).momentum_x - 4 * layer.node(right-1, j).momentum_x) / (2 * grid.dx());
        wall(0, j, left, 0);
        wall(right, j, end, 0);
    }
    // в углах скорость крышки разрывна, плотность продолжаем с боковых стенок
    result.node(0, top) = result.node(0, top - 1);
    result.node(right, top) = result.node(right, top - 1);
    for (std::size_t i = 1; i < right; ++i) {
        const double bottom = (4 * layer.node(i, 1).momentum_y - layer.node(i, 2).momentum_y) / (2 * grid.dy());
        const double lid = (layer.node(i, top-2).momentum_y - 4 * layer.node(i, top-1).momentum_y) / (2 * grid.dy());
        // вдоль крышки газ движется с постоянной скоростью
        const double tangent = u * (layer.node(i+1, top).density - layer.node(i-1, top).density) / (2 * grid.dx());
        wall(i, 0, bottom, 0);
        wall(i, top, lid + tangent, u);
    }
}

bool MacCormackSolver2D::is_steady(double dt) const {
    const double limit = config.cavity.tolerance * dt;
    for (std::size_t j = 0; j < grid.size_y(); ++j) {
        for (std::size_t i = 0; i < grid.size_x(); ++i) {
            const auto old = node_solution(i, j);
            const auto state = to_isothermal(next.node(i, j), c);
            if (std::abs(state.velocity_x - old.velocity_x) >= limit ||
                std::abs(state.velocity_y - old.velocity_y) >= limit) return false;
        } //на самом деле не оч хорошо считает. Так может быть что в каком то узле
        // скорость правда не меняется, но глобально меняется сильно. Потом переделать (например на л2-норму по всем узлам)
    }
    return true;
}
