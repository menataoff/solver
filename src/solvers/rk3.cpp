#include "solvers/rk3.hpp"

#include "physics/physics.hpp"
#include "state/state.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <utility>
#include <vector>

Rk3Solver::Rk3Solver(Config input, FaceReconstruction reconstruct)
    : GodunovSolver(std::move(input)), reconstruct_face(reconstruct) {
    if (reconstruct_face == nullptr) {
        throw std::invalid_argument("Для RK3 требуется функция реконструкции");
    }
    if (grid.ghost_layers() < 2) {
        throw std::invalid_argument("Для реконструкции RK3 нужны два слоя фиктивных ячеек");
    }
}

double Rk3Solver::stable_dt() const {
    const double cfl_step = GodunovSolver::stable_dt();
    if (config.solver.time_step == TimeStepMode::WenoSmooth) {
        // На равномерной сетке шаг CFL уже пропорционален dx.
        return cfl_step * std::min(1.0, std::pow(grid.width(0), 2.0 / 3.0));
    }
    return cfl_step;
}

void Rk3Solver::compute_fluxes(double /*dt*/) {
    reconstruct_faces(nullptr);
}

void Rk3Solver::save_reconstruction(DataManager& data_manager) {
    const auto path = data_manager.save_csv(
        config.output.reconstruction_file, config.output.overwrite,
        [this](std::ostream& out) {
            out << std::setprecision(17) << "time,x,face,cell,side,component,stencil,w0,w1,w2\n";
            reconstruct_faces(&out);
        });
    data_manager.log("Данные реконструкции сохранены в " + path);
}

// CHECK: CHAR_VARS
void Rk3Solver::reconstruct_faces(std::ostream* diagnostics) {
    const std::size_t cell_count = grid.size();
    std::vector<ConservativeState> averages;
    averages.reserve(cell_count + 4);

    averages.push_back(grid.left_ghost(1).c_state);
    averages.push_back(grid.left_ghost(0).c_state);
    for (std::size_t i = 0; i < cell_count; ++i) {
        averages.push_back(grid.cell(i).c_state);
    }
    averages.push_back(grid.right_ghost(0).c_state);
    averages.push_back(grid.right_ghost(1).c_state);

    const bool characteristic = config.solver.reconstruction_variables == ReconstructionVariables::Characteristic;
    const bool report_stencil = diagnostics && config.solver.reconstruction == "eno3";
    const auto component_names = characteristic
        ? std::array<const char*, 3>{"w1", "w2", "w3"}
        : std::array<const char*, 3>{"rho", "momentum", "energy"};

    // подробный замер только в отдельном прогоне, без записи диагностики граней
    using Clock = std::chrono::steady_clock;
    const bool timing = config.output.timing && !diagnostics;
    auto last = Clock::time_point{};
    auto measure = [&](double& seconds) {
        const auto now = Clock::now();
        seconds += std::chrono::duration<double>(now - last).count();
        last = now;
    };

    const auto reconstruct_state = [&](std::size_t center, std::size_t face,
                                       reconstruction::CellFace side,
                                       const std::optional<RoeBasis>& basis) {
        std::array<std::array<double, 5>, 3> component_averages{};
        for (std::size_t offset = 0; offset < component_averages.front().size(); ++offset) {
            const auto& state = averages[center - 2 + offset];
            const auto components = basis ? basis->to_characteristic(state)
                : std::array<double, 3>{state.density, state.momentum, state.energy};
            for (std::size_t component = 0; component < components.size(); ++component) {
                component_averages[component][offset] = components[component];
            }
        }

        if (timing) measure(stats.char_s);
        std::array<double, 3> face_components{};
        for (std::size_t component = 0; component < face_components.size(); ++component) {
            std::array<double, 3> weights{};
            face_components[component] = reconstruct_face(component_averages[component], side,
                                                           diagnostics ? &weights : nullptr);
            if (diagnostics) {
                // Правая сторона ячейки лежит слева от общей грани.
                const char* trace = side == reconstruction::CellFace::Right ? "left" : "right";
                *diagnostics << current_time() << ',' << grid.face(face) << ',' << face << ','
                             << center - 2 << ',' << trace << ',' << component_names[component] << ',';
                if (report_stencil) {
                    *diagnostics << (std::max_element(weights.begin(), weights.end()) - weights.begin());
                }
                *diagnostics << ',' << weights[0] << ',' << weights[1] << ',' << weights[2] << '\n';
            }
        }

        if (timing) measure(stats.recon_s);
        const auto face_state = basis ? basis->from_characteristic(face_components)
            : ConservativeState{face_components[0], face_components[1], face_components[2]};
        if (timing) measure(stats.char_s);
        const auto& average = averages[center];
        const auto scale_from_average = [&](double theta) {
            const double average_weight = 1.0 - theta;
            return ConservativeState{
                average_weight * average.density + theta * face_state.density,
                average_weight * average.momentum + theta * face_state.momentum,
                average_weight * average.energy + theta * face_state.energy,
            };
        };

        // CHECK: POSITIVITY
        // Сжимаем к среднему по (22.7). Проверяем и состояние на грани,
        // и оставшуюся часть среднего 2 * average - limited.
        for (double theta = 1.0; theta >= std::numeric_limits<double>::epsilon(); theta *= 0.5) {
            const auto limited = scale_from_average(theta);
            const auto remainder = scale_from_average(-theta);
            if (limited.density > 0.0 && remainder.density > 0.0) {
                const auto state = to_primitive(limited);
                if (is_valid_state(state) && is_valid_state(to_primitive(remainder))) {
                    return state;
                }
            }
        }

        return to_primitive(average);
    };

    using reconstruction::CellFace;
    const bool periodic = config.boundary.left.type == BoundaryType::Periodic;
    const std::size_t face_count = cell_count + (periodic ? 0 : 1);
    for (std::size_t face = 0; face < face_count; ++face) {
        // Физическая ячейка i находится в averages[i + 2].
        const std::size_t left_center = face == 0 && periodic ? cell_count + 1 : face + 1;
        const std::size_t right_center = face + 2;
        if (timing) last = Clock::now();
        std::optional<RoeBasis> basis;
        if (characteristic) {
            basis = make_roe_basis(to_primitive(averages[left_center]),
                                   to_primitive(averages[right_center]));
        }

        auto left = face > 0 || periodic
            ? reconstruct_state(left_center, face, CellFace::Right, basis)
            : to_primitive(averages[left_center]);
        if (timing) last = Clock::now();
        auto right = face < cell_count
            ? reconstruct_state(right_center, face, CellFace::Left, basis)
            : to_primitive(averages[right_center]);
        if (diagnostics) continue;

        if (face == 0 && config.boundary.left.type == BoundaryType::Wall) {
            left = right;
            left.velocity = -left.velocity;
        }
        if (face == cell_count && config.boundary.right.type == BoundaryType::Wall) {
            right = left;
            right.velocity = -right.velocity;
        }
        if (timing) last = Clock::now();
        grid.flux(face) = riemann.compute_flux(left, right);
        if (timing) measure(stats.flux_s);
    }
    if (periodic && !diagnostics) {
        // Грани 0 и cell_count представляют один периодический стык.
        grid.flux(cell_count) = grid.flux(0);
    }
}

// CHECK: RK3_SSP
void Rk3Solver::update_grid(double dt) {
    Grid initial_grid = grid;
    const std::size_t cell_count = grid.size();
    std::vector<ConservativeState> next(cell_count);

    const auto update_stage = [&](double initial_weight, double euler_weight) {
        apply_boundary();
        compute_fluxes(dt);

        for (std::size_t i = 0; i < cell_count; ++i) {
            const auto euler = balance(grid.cell(i).c_state,
                                       grid.flux(i), grid.flux(i + 1),
                                       dt / grid.width(i));
            const auto& initial = initial_grid.cell(i).c_state;
            next[i] = {
                initial_weight * initial.density + euler_weight * euler.density,
                initial_weight * initial.momentum + euler_weight * euler.momentum,
                initial_weight * initial.energy + euler_weight * euler.energy,
            };

            if (!(next[i].density > 0.0) || !is_valid_state(to_primitive(next[i]))) {
                throw RetryStep{};
            }
        }

        // Записываем стадию целиком после проверки всех ячеек.
        for (std::size_t i = 0; i < cell_count; ++i) {
            grid.cell(i).c_state = next[i];
        }
    };

    try {
        update_stage(0.0, 1.0);
        update_stage(3.0 / 4.0, 1.0 / 4.0);
        update_stage(1.0 / 3.0, 2.0 / 3.0);
    } catch (...) {
        grid = std::move(initial_grid);
        throw;
    }
}
