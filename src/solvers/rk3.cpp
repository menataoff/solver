#include "solvers/rk3.hpp"

#include "state/state.hpp"

#include <array>
#include <cstddef>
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

    grid.flux(0) = riemann.compute_flux(to_primitive(averages[1]),
                                       to_primitive(averages[2]));

    // Физическая ячейка i находится в averages[i + 2].
    for (std::size_t face = 1; face < cell_count; ++face) {
        std::array<ConservativeState, 5> left_window{};
        std::array<ConservativeState, 5> right_window{};
        for (std::size_t offset = 0; offset < left_window.size(); ++offset) {
            left_window[offset] = averages[face - 1 + offset];
            right_window[offset] = averages[face + offset];
        }

        const auto left = to_primitive(left_window[2]);
        const auto right = to_primitive(right_window[2]);
        grid.flux(face) = riemann.compute_flux(left, right);
    }

    grid.flux(cell_count) = riemann.compute_flux(to_primitive(averages[cell_count + 1]),
                                                to_primitive(averages[cell_count + 2]));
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
