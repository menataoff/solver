#include "solvers/solver.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>
#include <ctime>

Solver::Solver(Config input) : config(std::move(input)) {
    const auto& domain = config.domain;
    if (config.grid.cells == 0 || config.grid.cells == std::numeric_limits<std::size_t>::max()
            || !std::isfinite(domain.x_min) || !std::isfinite(domain.x_max)
            || !(domain.x_min < domain.x_max))
        throw std::invalid_argument("Некорректные параметры сетки");
    if (!std::isfinite(config.gas.gamma) || config.gas.gamma <= 1)
        throw std::invalid_argument("gas.gamma должен быть больше 1");
    if (config.initial.profile.empty()) {
        if ((!config.problem.scalar() && (!is_valid_state(config.initial.left)
                || !is_valid_state(config.initial.right)))
                || !(domain.x_min < domain.discontinuity && domain.discontinuity < domain.x_max))
            throw std::invalid_argument("Некорректное начальное условие");
    }
    if (!std::isfinite(config.grid.cfl) || config.grid.cfl <= 0 || config.grid.cfl > 1)
        throw std::invalid_argument("CFL должен быть в интервале (0, 1]");
    if (!config.output.console_output && config.output.file.empty())
        throw std::invalid_argument("Не задан файл вывода");
    const auto& boundary = config.boundary;
    if ((boundary.left.type == BoundaryType::Periodic) != (boundary.right.type == BoundaryType::Periodic))
        throw std::invalid_argument("Периодическими должны быть обе границы");
    env = config.gas;
}

double Solver::current_time() const { return time; }

std::vector<SolutionPoint> Solver::get_solution() const {
    const auto n = config.grid.cells;
    std::vector<SolutionPoint> points;
    auto add_point = [&](double x, std::size_t i) {

        double x_left = face(i);
        double x_right = face(i + 1);

        points.push_back({x, cell_solution(i), config.problem.scalar(), x_left, x_right});
    };
    if (config.output.mode == "point") {
        const double x = config.output.sample_x;
        if (!std::isfinite(x) || x < face(0) || x > face(n))
            throw std::invalid_argument("Точка вывода находится вне сетки");
        std::size_t i = 0;
        while (i + 1 < n && x >= face(i + 1)) ++i;
        add_point(x, i);
    } else if (config.output.mode == "profile") {
        points.reserve(n);
        for (std::size_t i = 0; i < n; ++i)
            add_point(0.5 * (face(i) + face(i + 1)), i);
    } else {
        throw std::invalid_argument("Неизвестный режим вывода");
    }

    return points;
}

void Solver::save_results() {

    const auto points = get_solution();

    if (config.output.console_output)
        std::cout << "# t=" << std::setprecision(17) << time << '\n';

    data_manager.write_output(config.output, points);
    const auto& output = config.output;
    if (!output.tables.empty()) {
        data_manager.append_solution(output.tables, output.run_id, points);
        data_manager.append_stats(output.tables, output.run_id, config, stats, semenov_passes);
    }
}

void Solver::solve() {
    env = config.gas;
    const double end_time = config.output.sample_time;
    if (!std::isfinite(end_time) || end_time <= time)
        throw std::invalid_argument("Конечное время должно быть больше текущего");


    stats = {};

    const bool linear = config.problem.linear();
    const bool periodic = config.boundary.left.type == BoundaryType::Periodic;
    std::vector<double> q(linear ? config.grid.cells : 0);

    apply_boundary();

    while (true) {
        if (linear) {
            for (std::size_t i = 0; i < q.size(); ++i)
                q[i] = cell_solution(i).density;
            update_tv(stats, total_variation(q, periodic));
        }

        if (time >= end_time) break;

        std::clock_t start = std::clock();

        const double allowed = stable_dt();
        if (!std::isfinite(allowed) || allowed <= 0)
            throw std::runtime_error("Схема вернула некорректный шаг времени");
        try {
            advance(std::min(allowed, end_time - time));
        } catch (const std::runtime_error&) {
            // сохраняем время и число принятых шагов до отказа, без фиктивного профиля
            if (!config.output.tables.empty()) {
                stats.cpu_s += double(std::clock() - start) / CLOCKS_PER_SEC;
                auto partial = config;
                partial.output.sample_time = time;
                data_manager.append_stats(config.output.tables, config.output.run_id,
                                          partial, stats, semenov_passes);
            }
            throw;
        }

        stats.steps++;

        if (end_time - time <= 1e-12 * end_time) //добавил поправку ко времени чтобы не делать лишний шаг
            time = end_time;

        apply_boundary();

        std::clock_t finish = std::clock();

        stats.cpu_s += double(finish - start) / CLOCKS_PER_SEC;
    }
    save_results();
    if (!config.output.reconstruction_file.empty()) {
        save_reconstruction(data_manager);
    }
    if (config.solver.semenov()) {
        data_manager.log("Проходы Семёнова — всего " + std::to_string(semenov_passes.total)
            + ", максимум на одну скалярную реконструкцию " + std::to_string(semenov_passes.maximum));
    }
}

void Solver::advance(double dt) {
    for (int attempt = 0; attempt <= 20; ++attempt) {
        if (time + dt <= time) throw std::runtime_error("Шаг времени слишком мал");
        try {
            update_grid(dt);
            time = std::min(time + dt, config.output.sample_time);
            return;
        } catch (const RetryStep&) {
            dt *= 0.5;
        }
    }
    throw std::runtime_error("Не удалось подобрать допустимый шаг");
}
