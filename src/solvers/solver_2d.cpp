#include "solvers/solver_2d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>

Solver2D::Solver2D(Config input)
    : config(std::move(input)),
      grid(config.grid.nx, config.grid.ny, config.domain.length_x, config.domain.length_y),
      next(grid) {
    if (!std::isfinite(config.grid.cfl) || config.grid.cfl <= 0 || config.grid.cfl > 1)
        throw std::invalid_argument("CFL должен быть в интервале (0, 1]");
    if (!std::isfinite(config.output.sample_time) || config.output.sample_time <= 0)
        throw std::invalid_argument("Конечное время должно быть положительным");
    env = config.gas;
    initialize_grid();
}

void Solver2D::initialize_grid() {
    const auto& cavity = config.cavity;
    const auto top = grid.size_y() - 1;
    // газ в покое, на крышке задаём скорость прилипания, углы принадлежат боковым стенкам
    for (std::size_t j = 0; j <= top; ++j)
        for (std::size_t i = 0; i < grid.size_x(); ++i)
            grid.node(i, j) = {cavity.density, 0, 0, 0};

    for (std::size_t i = 1; i + 1 < grid.size_x(); ++i)
        grid.node(i, top).momentum_x = cavity.density * cavity.lid_velocity;
}

double Solver2D::current_time() const { return time; }
const Grid2D& Solver2D::get_solution() const { return grid; }

void Solver2D::save_results() {
    std::vector<SolutionPoint2D> points;
    points.reserve(grid.size_x() * grid.size_y());
    for (std::size_t j = 0; j < grid.size_y(); ++j)
        for (std::size_t i = 0; i < grid.size_x(); ++i)
            points.push_back({grid.x(i), grid.y(j), node_solution(i, j)});

    if (config.output.console_output) {
        std::cout << "# t=" << std::setprecision(17) << time << '\n';
        data_manager.write_output(config.output, points);
    } else {
        std::ostringstream label;
        label << std::setprecision(17) << time;
        const std::filesystem::path base(config.output.file);
        OutputConfig output = config.output;
        output.file = (base.parent_path() / (base.stem().string() + "_t_" + label.str()
                         + (base.extension().empty() ? ".csv" : base.extension().string()))).string();
        data_manager.write_output(output, points);
    }
}

void Solver2D::solve() {
    env = config.gas;
    save_results();
    while (time < config.output.sample_time) {
        const double dt = stable_dt();
        if (!std::isfinite(dt) || dt <= 0)
            throw std::runtime_error("Схема вернула некорректный шаг времени");
        const bool steady = advance(std::min(dt, config.output.sample_time - time));
        if (steady || time >= config.output.sample_time || step % config.output.save_every == 0)
            save_results();
        if (steady) break;
    }
}

bool Solver2D::advance(double dt) {
    for (int attempt = 0; attempt <= 20; ++attempt) {
        if (time + dt <= time) throw std::runtime_error("Шаг времени слишком мал");
        try {
            // пока шаг не принят, в grid остаётся исходный слой, в next считаем новый
            update_grid(dt);
        } catch (const RetryStep&) {
            dt *= 0.5;
            continue;
        }

        const bool steady = is_steady(dt);
        std::swap(grid, next);
        time = std::min(time + dt, config.output.sample_time);
        ++step;
        return steady;
    }
    throw std::runtime_error("Не удалось подобрать допустимый шаг");
}
