#include "solvers/lagrange.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

static LagrangeGrid make_grid(const Config& config) {
    if (config.solver.linear())
        throw std::invalid_argument("Для массовой сетки нужны начальные состояния газа");

    const auto& domain = config.domain;
    const auto& left = config.initial.left;
    const auto& right = config.initial.right;
    const auto n = config.grid.cells;
    const double m_left = left.density * (domain.discontinuity - domain.x_min);
    const double m_right = right.density * (domain.x_max - domain.discontinuity);
    const double h = (m_left + m_right) / n;

    // Равномерный шаг по массе. На каждой стороне разрыва dx = ds / ρ.
    std::vector<double> positions(n + 1);
    positions.front() = domain.x_min;
    positions.back() = domain.x_max;
    for (std::size_t i = 1; i < n; ++i) {
        const double s = i * h;
        if (s <= m_left) positions[i] = domain.x_min + s / left.density;
        else positions[i] = domain.discontinuity + (s - m_left) / right.density;
    }
    return LagrangeGrid(std::move(positions), h);
}

LagrangeSolver::LagrangeSolver(Config input)
    : Solver(std::move(input)), grid(make_grid(config)) {
    const auto& left = config.initial.left;
    const auto& right = config.initial.right;
    const double x0 = config.domain.discontinuity;

    for (std::size_t i = 0; i < grid.size(); ++i) {
        // Давление усредняем по объёму, чтобы сохранить внутреннюю энергию.
        const double share = std::clamp((x0 - grid.node(i).x) / grid.width(i), 0.0, 1.0);
        const double p = share * left.pressure + (1 - share) * right.pressure;
        grid.cell(i) = {p * grid.specific_volume(i) / (env.gamma - 1), p, 0.0};
    }

    // Начальные скорости при t = 0 усредняем по массе, относящейся к узлу.
    const double m_left = left.density * (x0 - config.domain.x_min);
    const double h = grid.cell_mass();
    for (std::size_t i = 0; i <= grid.size(); ++i) {
        const double start = i == 0 ? 0 : (i - 0.5) * h;
        const double share = std::clamp((m_left - start) / grid.node_mass(i), 0.0, 1.0);
        grid.node(i).velocity = share * left.velocity + (1 - share) * right.velocity;
    }
}

void LagrangeSolver::apply_boundary() {
    if (grid.has_inverted_cells())
        throw std::runtime_error("Узлы лагранжевой сетки пересеклись");

    auto& left = grid.node(0);
    auto& right = grid.node(grid.size());
    if (config.boundary.left.type == BoundaryType::Periodic) {
        left.velocity = right.velocity = 0.5 * (left.velocity + right.velocity);
        return;
    }

    auto apply = [](LagrangeNode& node, const BoundarySideConfig& boundary) {
        if (boundary.type == BoundaryType::Wall) node.velocity = 0;
        if (boundary.type == BoundaryType::Fixed) {
            if (!std::isfinite(boundary.state.velocity))
                throw std::invalid_argument("Некорректная скорость поршня");
            node.velocity = boundary.state.velocity;
        }
        if (boundary.type == BoundaryType::Mixed)
            throw std::invalid_argument("Для mixed не задано условие на подвижном узле");
        // На открытой границе скорость определяет схема из баланса давлений.
    };
    apply(left, config.boundary.left);
    apply(right, config.boundary.right);
}

double LagrangeSolver::face(std::size_t index) const {
    return grid.node(index).x;
}

PrimitiveState LagrangeSolver::cell_solution(std::size_t index) const {
    const double u = 0.5 * (grid.node(index).velocity + grid.node(index + 1).velocity);
    return {grid.density(index), u, grid.cell(index).pressure};
}
