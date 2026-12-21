#include "solvers/rk3.hpp"

#include "physics/physics.hpp"
#include "state/state.hpp"

#include <array>
#include <cstddef>
#include <limits>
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

// CHECK: CHAR_VARS
void Rk3Solver::compute_fluxes(double /*dt*/) {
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

    const auto reconstruct_state = [this](const std::array<ConservativeState, 5>& window,
                                          const RoeBasis& basis,
                                          reconstruction::CellFace side) {
        std::array<std::array<double, 5>, 3> characteristic_averages{};
        for (std::size_t offset = 0; offset < window.size(); ++offset) {
            const auto waves = basis.to_characteristic(window[offset]);
            for (std::size_t component = 0; component < waves.size(); ++component) {
                characteristic_averages[component][offset] = waves[component];
            }
        }

        std::array<double, 3> face_waves{};
        for (std::size_t component = 0; component < face_waves.size(); ++component) {
            face_waves[component] = reconstruct_face(characteristic_averages[component], side);
        }

        const auto face_state = basis.from_characteristic(face_waves);
        const auto& average = window[2];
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

    // Физическая ячейка i находится в averages[i + 2].
    for (std::size_t face = 1; face < cell_count; ++face) {
        std::array<ConservativeState, 5> left_window{};
        std::array<ConservativeState, 5> right_window{};
        for (std::size_t offset = 0; offset < left_window.size(); ++offset) {
            left_window[offset] = averages[face - 1 + offset];
            right_window[offset] = averages[face + offset];
        }

        const auto basis = make_roe_basis(to_primitive(left_window[2]), to_primitive(right_window[2]));
        const auto left = reconstruct_state(left_window, basis, reconstruction::CellFace::Right);
        const auto right = reconstruct_state(right_window, basis, reconstruction::CellFace::Left);
        grid.flux(face) = riemann.compute_flux(left, right);
    }

    std::array<ConservativeState, 5> first_window{};
    std::array<ConservativeState, 5> last_window{};
    for (std::size_t offset = 0; offset < first_window.size(); ++offset) {
        first_window[offset] = averages[offset];
        last_window[offset] = averages[cell_count - 1 + offset];
    }

    const auto first_center = to_primitive(first_window[2]);
    const auto last_center = to_primitive(last_window[2]);
    if (config.boundary.left.type == BoundaryType::Periodic) {
        // Грани 0 и cell_count представляют один периодический стык.
        const auto basis = make_roe_basis(last_center, first_center);
        const auto left = reconstruct_state(last_window, basis, reconstruction::CellFace::Right);
        const auto right = reconstruct_state(first_window, basis, reconstruction::CellFace::Left);
        const auto periodic_flux = riemann.compute_flux(left, right);
        grid.flux(0) = periodic_flux;
        grid.flux(cell_count) = periodic_flux;
        return;
    }

    auto left_exterior = to_primitive(averages[1]);
    const auto left_basis = make_roe_basis(left_exterior, first_center);
    const auto left_interior = reconstruct_state(first_window, left_basis, reconstruction::CellFace::Left);
    if (config.boundary.left.type == BoundaryType::Wall) {
        left_exterior = left_interior;
        left_exterior.velocity = -left_exterior.velocity;
    }
    grid.flux(0) = riemann.compute_flux(left_exterior, left_interior);

    auto right_exterior = to_primitive(averages[cell_count + 2]);
    const auto right_basis = make_roe_basis(last_center, right_exterior);
    const auto right_interior = reconstruct_state(last_window, right_basis, reconstruction::CellFace::Right);
    if (config.boundary.right.type == BoundaryType::Wall) {
        right_exterior = right_interior;
        right_exterior.velocity = -right_exterior.velocity;
    }
    grid.flux(cell_count) = riemann.compute_flux(right_interior, right_exterior);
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
