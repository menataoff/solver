#include "solvers/gkr.hpp"
#include "physics/physics.hpp"
#include "reconstruction/kolgan.hpp"

#include <cmath>
#include <stdexcept>

reconstruction::CellFaceStates GkrSolver::reconstruct_cell_faces(
    std::size_t cell_index,
    const PrimitiveState& center,
    const PrimitiveState& increment,
    double dt) const {
    const auto faces = reconstruction::kolgan_face_states(center, increment);
    if (!is_valid_state(faces.left) || !is_valid_state(faces.right)) {
        throw std::runtime_error(
            "Некорректное состояние на краю ячейки в предикторе ГКР");
    }

    const Flux left = physical_flux(faces.left);
    const Flux right = physical_flux(faces.right);
    const auto& old = grid.cell(cell_index).c_state;
    const auto predicted = balance(old, left, right, dt / grid.width(cell_index));
    if (!std::isfinite(predicted.density) || predicted.density <= 0.0) {
        throw std::runtime_error("Некорректная плотность в предикторе ГКР");
    }

    const PrimitiveState predicted_center = to_primitive(predicted);
    if (!is_valid_state(predicted_center)) {
        throw std::runtime_error("Некорректное состояние в предикторе ГКР");
    }

    const PrimitiveState half_center{
        0.5 * center.density + 0.5 * predicted_center.density,
        0.5 * center.velocity + 0.5 * predicted_center.velocity,
        0.5 * center.pressure + 0.5 * predicted_center.pressure
    };
    return reconstruction::kolgan_face_states(half_center, increment);
}
