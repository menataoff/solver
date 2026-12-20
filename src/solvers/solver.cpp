#include "solvers/solver.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

std::vector<double> make_faces(const Config& config) {
    const auto n = config.grid.cells;
    const double x_min = config.domain.x_min;
    const double x_max = config.domain.x_max;
    if (n == 0 || n == std::numeric_limits<std::size_t>::max()
            || !std::isfinite(x_min) || !std::isfinite(x_max) || !(x_min < x_max))
        throw std::invalid_argument("Некорректные параметры сетки");
    const double dx = (x_max - x_min) / n;
    if (!std::isfinite(dx) || dx <= 0) throw std::invalid_argument("Некорректная ширина ячейки");
    std::vector<double> faces(n + 1);
    for (std::size_t i = 0; i < n; ++i) faces[i] = x_min + i * dx;
    faces[n] = x_max;
    return faces;
}

} // namespace

Solver::Solver(Config config)
    : config(std::move(config)), grid(make_faces(this->config), this->config.grid.ghost_layers) {
    if (grid.ghost_layers() == 0 || grid.ghost_layers() > grid.size())
        throw std::invalid_argument("Число призрачных слоев должно быть от 1 до числа ячеек");
    if (!std::isfinite(this->config.gas.gamma) || this->config.gas.gamma <= 1
            || (!this->config.solver.linear() && (!is_valid_state(this->config.initial.left)
                || !is_valid_state(this->config.initial.right)))
            || !(this->config.domain.x_min < this->config.domain.discontinuity
                 && this->config.domain.discontinuity < this->config.domain.x_max))
        throw std::invalid_argument("Некорректное начальное условие");
    if (!std::isfinite(this->config.grid.cfl) || this->config.grid.cfl <= 0 || this->config.grid.cfl > 1)
        throw std::invalid_argument("CFL должен быть в интервале (0, 1]");
    if (!this->config.output.console_output && this->config.output.file.empty())
        throw std::invalid_argument("Не задан файл вывода");
    env = this->config.gas;

    const auto left = cell_state(this->config.initial.left);
    const auto right = cell_state(this->config.initial.right);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const double share = std::clamp((this->config.domain.discontinuity - grid.left_face(i))
                                        / grid.width(i), 0.0, 1.0); //если разрыв меньше 0 (вне ячейки), то значит в ячейке правое состояние,
                                        //если больше 1, то левое состояние, иначе разрыв внутри ячейки и надо усреднять взвешенно
        const double other = 1.0 - share;
        grid.cell(i).c_state = {   
            share * left.density + other * right.density,
            share * left.momentum + other * right.momentum,
            share * left.energy + other * right.energy
        };
    }
}

ConservativeState Solver::cell_state(PrimitiveState state) const {
    if (config.solver.linear()) return {state.density, 0, 0};
    return to_conservative(state);
}

double Solver::current_time() const { return time; }

void Solver::fill_ghost_cells([[maybe_unused]] double current_time) {
    env = config.gas;
    const auto& left = config.boundary.left;
    const auto& right = config.boundary.right;
    const std::size_t n = grid.size();
    if ((left.type == BoundaryType::Periodic) != (right.type == BoundaryType::Periodic))
        throw std::invalid_argument("Периодическими должны быть обе границы");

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
                    if (!config.solver.linear() && !is_valid_state(boundary.state))
                        throw std::invalid_argument("Некорректное фиксированное состояние на границе");
                    ghost.c_state = cell_state(boundary.state);
                    break;
                case BoundaryType::Periodic:
                    ghost = grid.cell(is_left ? n - 1 - layer : layer);
                    break;
                case BoundaryType::Mixed:
                    throw std::invalid_argument("для mixed пока не определено правило заполнения призрачных ячеек");
            }
        };
        fill(left, true);
        fill(right, false);
    }
}

void Solver::save_results(double current_time) {
    env = config.gas;
    std::vector<SolutionPoint> points;
    auto add_point = [&](double x, std::size_t i) {
        const auto& state = grid.cell(i).c_state;
        if (config.solver.linear()) points.push_back({x, {state.density, 0, 0}, true});
        else points.push_back({x, to_primitive(state)});
    };
    if (config.output.mode == "point") {
        const double x = config.output.sample_x;
        if (!std::isfinite(x) || x < grid.face(0) || x > grid.face(grid.size()))
            throw std::invalid_argument("Точка вывода находится вне сетки");
        std::size_t i = 0;
        while (i + 1 < grid.size() && x >= grid.right_face(i)) ++i;
        add_point(x, i);
    } else if (config.output.mode == "profile") {
        points.reserve(grid.size());
        for (std::size_t i = 0; i < grid.size(); ++i)
            add_point(grid.center(i), i);
    } else {
        throw std::invalid_argument("Неизвестный режим вывода");
    }

    if (config.output.console_output) {
        std::cout << "# t=" << std::setprecision(17) << current_time << '\n';
        data_manager.write_output(config.output, points);
    } else {
        std::ostringstream label;
        label << std::setprecision(17) << current_time;
        const std::filesystem::path base(config.output.file);
        OutputConfig output = config.output;
        output.file = (base.parent_path() / (base.stem().string() + "_t_" + label.str()
                         + (base.extension().empty() ? ".csv" : base.extension().string()))).string();
        data_manager.write_output(output, points);
    }
}

void Solver::solve() {
    env = config.gas;
    const double end_time = config.output.sample_time;
    if (!std::isfinite(end_time) || end_time <= time)
        throw std::invalid_argument("Конечное время должно быть больше текущего");
    fill_ghost_cells(time);
    save_results(time);
    while (time < end_time) {
        const double allowed = stable_dt();
        if (!std::isfinite(allowed) || allowed <= 0)
            throw std::runtime_error("Схема вернула некорректный шаг времени");
        const double dt = std::min(allowed, end_time - time);
        if (time + dt <= time) throw std::runtime_error("Шаг времени слишком мал");
        update_grid(dt);
        time += dt;
        if (time > end_time) time = end_time;
        fill_ghost_cells(time);
        save_results(time);
    }
}
