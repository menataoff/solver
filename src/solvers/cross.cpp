#include "solvers/cross.hpp"
#include "viscosity/viscosity.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

CrossSolver::CrossSolver(Config input) : LagrangeSolver(std::move(input)) {
    const auto& scheme = config.solver.solver;
    nu1 = (scheme == "cross_q0" || scheme == "cross_q2") ? 0 : config.solver.nu1;
    nu2 = (scheme == "cross_q0" || scheme == "cross_q1") ? 0 : config.solver.nu2;
    apply_boundary();
    compute_viscosity(grid);
}

static double velocity_jump(const LagrangeGrid& layer, std::size_t i) {
    return layer.node(i + 1).velocity - layer.node(i).velocity;
}

static double kinetic(const LagrangeGrid& layer, std::size_t i) {
    const double left = layer.node(i).velocity;
    const double right = layer.node(i + 1).velocity;
    return 0.25 * (left * left + right * right);
}

double CrossSolver::stable_dt() const {
    double dt = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const double c = std::sqrt(env.gamma * grid.cell(i).pressure / grid.density(i));
        const double compression = std::max(0.0, -velocity_jump(grid, i));
        // При сжатии дополнительно ограничиваем шаг из-за вязкости и сближения узлов.
        const double speed = c + std::max(compression, 2 * (nu1 * c + 2 * nu2 * compression));
        dt = std::min(dt, grid.width(i) / speed);
    }
    return config.grid.cfl * dt;
}

void CrossSolver::compute_viscosity(LagrangeGrid& layer) const {
    for (std::size_t i = 0; i < layer.size(); ++i) {
        auto& cell = layer.cell(i);
        const double rho = layer.density(i);
        const double c = std::sqrt(env.gamma * cell.pressure / rho);
        cell.viscosity = artificial_viscosity(rho, c, velocity_jump(layer, i), nu1, nu2);
    }
}

double CrossSolver::node_pressure(const std::vector<double>& p, std::size_t i) const {
    if (i > 0 && i < grid.size()) return 0.5 * (p[i - 1] + p[i]);
    if (config.boundary.left.type == BoundaryType::Periodic) return 0.5 * (p.back() + p.front());
    if (i == 0) return config.boundary.left.type == BoundaryType::Open
        ? config.initial.left.pressure : p.front();
    return config.boundary.right.type == BoundaryType::Open
        ? config.initial.right.pressure : p.back();
}

void CrossSolver::update_velocity(LagrangeGrid& next, const std::vector<double>& p, double dt) const {
    const auto n = grid.size();
    for (std::size_t i = 1; i < n; ++i)
        next.node(i).velocity += dt * (p[i - 1] - p[i]) / grid.cell_mass();

    // На концах масса h/2. У стенки и поршня скорость уже задана в apply_boundary().
    next.node(0).velocity += dt * (node_pressure(p, 0) - p.front()) / grid.node_mass(0);
    next.node(n).velocity += dt * (p.back() - node_pressure(p, n)) / grid.node_mass(n);
}

void CrossSolver::move_nodes(LagrangeGrid& next, double dt) const {
    for (std::size_t i = 0; i <= grid.size(); ++i) {
        double u = next.node(i).velocity;
        if (config.solver.energy == CrossEnergy::Weighted)
            u = 0.5 * (grid.node(i).velocity + u);
        next.node(i).x = grid.node(i).x + dt * u;
    }
    if (next.has_inverted_cells()) throw RetryStep{};
}

// CHECK: CROSS_ENERGY
void CrossSolver::update_energy(LagrangeGrid& next, const std::vector<double>& p, double dt) const {
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const auto& old = grid.cell(i);
        auto& cell = next.cell(i);
        const double volume = next.specific_volume(i);
        const double dv = volume - grid.specific_volume(i);
        double e = old.internal_energy;
        switch (config.solver.energy) {
            case CrossEnergy::Internal: {
                // (13.7) Среднее термодинамическое давление и вязкость старого слоя.
                const double factor = 1 + 0.5 * (env.gamma - 1) * dv / volume;
                if (factor <= 0) throw RetryStep{};
                e = (e - (0.5 * old.pressure + old.viscosity) * dv) / factor;
                break;
            }
            case CrossEnergy::Total: {
                // (13.10) Поток полной энергии через узел равен P*u.
                const double left = node_pressure(p, i) * next.node(i).velocity;
                const double right = node_pressure(p, i + 1) * next.node(i + 1).velocity;
                e += kinetic(grid, i) - kinetic(next, i) + dt * (left - right) / grid.cell_mass();
                break;
            }
            case CrossEnergy::Weighted:
                // (13.18) Те же давление и средняя скорость, что в уравнении движения.
                e -= p[i] * dv;
                break;
        }
        cell.internal_energy = e;
        cell.pressure = (env.gamma - 1) * e / volume;
        if (!std::isfinite(e) || e <= 0 || !std::isfinite(cell.pressure) || cell.pressure <= 0)
            throw RetryStep{};
    }
}

static double pressure(const LagrangeCell& cell) {
    return cell.pressure + cell.viscosity;
}

// CHECK: CROSS_STEP
void CrossSolver::update_grid(double dt) {
    std::vector<double> p(grid.size());
    for (std::size_t i = 0; i < grid.size(); ++i) p[i] = pressure(grid.cell(i));

    const bool internal = config.solver.energy == CrossEnergy::Internal;
    LagrangeGrid next = grid;
    for (int iteration = 0; iteration < 40; ++iteration) {
        if (iteration > 0) next = grid;
        update_velocity(next, p, internal ? 0.5 * dt : dt);
        move_nodes(next, dt);
        update_energy(next, p, dt);
        compute_viscosity(next);

        if (internal) {
            // До перемещения скорость была на полушаге. Для вывода доводим её до t + dt.
            for (std::size_t i = 0; i < grid.size(); ++i) p[i] = pressure(next.cell(i));
            update_velocity(next, p, 0.5 * dt);
            compute_viscosity(next);
        }
        if (config.solver.energy == CrossEnergy::Weighted) {
            // Простые итерации по давлению при всех весах 1/2.
            double error = 0;
            for (std::size_t i = 0; i < grid.size(); ++i) {
                const double mean = 0.5 * (pressure(grid.cell(i)) + pressure(next.cell(i)));
                error = std::max(error, std::abs(mean - p[i]) / mean);
                p[i] = mean;
            }
            if (error > 1e-10) continue;
        }
        grid = std::move(next);
        return;
    }
    throw RetryStep{};
}
