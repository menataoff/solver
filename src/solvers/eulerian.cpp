#include "solvers/eulerian.hpp"
#include "physics/profiles.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

static std::vector<double> make_faces(const Config& config) {
    const auto n = config.grid.cells;
    const double x_min = config.domain.x_min;
    const double x_max = config.domain.x_max;
    const double dx = (x_max - x_min) / n;
    if (!std::isfinite(dx) || dx <= 0) throw std::invalid_argument("Некорректная ширина ячейки");
    std::vector<double> faces(n + 1);
    for (std::size_t i = 0; i < n; ++i) faces[i] = x_min + i * dx;
    faces[n] = x_max;
    return faces;
}

EulerianSolver::EulerianSolver(Config input)
    : Solver(std::move(input)), grid(make_faces(config), config.grid.ghost_layers) {
    if (grid.ghost_layers() == 0 || grid.ghost_layers() > grid.size())
        throw std::invalid_argument("Число слоёв фиктивных ячеек должно быть от 1 до числа ячеек");

    if (config.initial.profile == "smooth") {
        // средняя плотность в ячейке для rho = 1 + 0.2 sin(2 pi x)
        const double k = 2 * std::acos(-1.0);
        for (std::size_t i = 0; i < grid.size(); ++i) {
            double a = grid.face(i);
            double b = grid.face(i + 1);
            double rho = 1 + 0.2 * (std::cos(k * a) - std::cos(k * b)) / (k * (b - a));
            grid.cell(i).c_state = to_conservative(PrimitiveState{rho, 1, 1});
        }
        return;
    }

    if (config.solver.scalar() && !config.initial.profile.empty()) {

        for (std::size_t i = 0; i < grid.size(); ++i) {

            double x_l = grid.face(i);
            double x_r = grid.face(i + 1);

            double q = linear_average(x_l, x_r, 0.0,
                                    config.solver.speed,
                                    config.initial.profile);

            grid.cell(i).c_state = {q, 0.0, 0.0};
        }

        return;
    } // заполнение начальных данных для определнных профилей

    const auto left = cell_state(config.initial.left);
    const auto right = cell_state(config.initial.right);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const double share = std::clamp((config.domain.discontinuity - grid.left_face(i))
                                        / grid.width(i), 0.0, 1.0);
        const double other = 1.0 - share;
        grid.cell(i).c_state = {
            share * left.density + other * right.density,
            share * left.momentum + other * right.momentum,
            share * left.energy + other * right.energy
        };
    }
}

ConservativeState EulerianSolver::cell_state(PrimitiveState state) const {
    if (config.solver.scalar()) return {state.density, 0, 0};
    return to_conservative(state);
}

void EulerianSolver::apply_boundary() {
    const auto& left = config.boundary.left;
    const auto& right = config.boundary.right;
    const std::size_t n = grid.size();

    for (std::size_t layer = 0; layer < grid.ghost_layers(); ++layer) {
        auto fill = [&](const BoundarySideConfig& boundary, bool is_left) {
            Cell& ghost = is_left ? grid.left_ghost(layer) : grid.right_ghost(layer);
            const Cell& near = grid.cell(is_left ? 0 : n - 1);
            switch (boundary.type) {
                case BoundaryType::Open:
                    ghost = near;
                    break;
                case BoundaryType::Wall:
                    ghost = grid.cell(is_left ? layer : n - 1 - layer);
                    ghost.c_state.momentum = -ghost.c_state.momentum;
                    break;
                case BoundaryType::Fixed:
                    if (!config.solver.scalar() && !is_valid_state(boundary.state))
                        throw std::invalid_argument("Некорректное фиксированное состояние на границе");
                    ghost.c_state = cell_state(boundary.state);
                    break;
                case BoundaryType::Periodic:
                    ghost = grid.cell(is_left ? n - 1 - layer : layer);
                    break;
                case BoundaryType::Mixed:
                    throw std::invalid_argument("для mixed пока не определено правило заполнения фиктивных ячеек");
            }
        };
        fill(left, true);
        fill(right, false);
    }
}

double EulerianSolver::face(std::size_t index) const {
    return grid.face(index);
}

PrimitiveState EulerianSolver::cell_solution(std::size_t index) const {
    const auto& state = grid.cell(index).c_state;
    if (config.solver.scalar()) return {state.density, 0, 0};
    return to_primitive(state);
}
