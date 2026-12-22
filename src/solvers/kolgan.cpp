#include "solvers/kolgan.hpp"
#include "reconstruction/minmod.hpp"
#include "reconstruction/semenov.hpp"

#include <vector>

// CHECK: KOLGAN_RECON
static PrimitiveState cell_increment(
    const PrimitiveState& left,
    const PrimitiveState& center,
    const PrimitiveState& right) {
    return {
        reconstruction::minmod(center.density - left.density, right.density - center.density),
        reconstruction::minmod(center.velocity - left.velocity, right.velocity - center.velocity),
        reconstruction::minmod(center.pressure - left.pressure, right.pressure - center.pressure),
    };
}

KolganSolver::CellFaceStates KolganSolver::face_states(
    const PrimitiveState& center,
    const PrimitiveState& increment) {
    const PrimitiveState left{
        center.density - 0.5 * increment.density,
        center.velocity - 0.5 * increment.velocity,
        center.pressure - 0.5 * increment.pressure
    };

    const PrimitiveState right{
        center.density + 0.5 * increment.density,
        center.velocity + 0.5 * increment.velocity,
        center.pressure + 0.5 * increment.pressure
    };

    return {left, right};
}

KolganSolver::CellFaceStates KolganSolver::reconstruct_cell_faces(
    std::size_t /*cell_index*/,
    const PrimitiveState& center,
    const PrimitiveState& increment,
    double /*dt*/) const {
    return face_states(center, increment);
}

void KolganSolver::compute_fluxes(double dt) {
    const std::size_t n = grid.size();

    std::vector<PrimitiveState> centers;
    centers.reserve(n + 2);
    centers.push_back(to_primitive(grid.left_ghost(0).c_state));

    for (std::size_t i = 0; i < n; ++i) {
        centers.push_back(to_primitive(grid.cell(i).c_state));
    }

    centers.push_back(to_primitive(grid.right_ghost(0).c_state));

    const auto& reconstruction_method = config.solver.reconstruction;
    const bool use_sequential = reconstruction_method == "semenov_sequential";
    const bool use_simultaneous = reconstruction_method == "semenov_simultaneous";
    const bool use_semenov = use_sequential || use_simultaneous;
    const bool periodic = config.boundary.left.type == BoundaryType::Periodic;
    const auto start = config.solver.semenov_start;
    std::vector<PrimitiveState> semenov_increments;
    if (use_sequential) {
        semenov_increments = reconstruction::semenov_sequential_increments(centers, periodic, start, &semenov_passes);
    } else if (use_simultaneous) {
        semenov_increments = reconstruction::semenov_simultaneous_increments(centers, periodic, start, &semenov_passes);
    }

    std::vector<CellFaceStates> edges;
    edges.reserve(n);

    for (std::size_t i = 0; i < n; ++i) {
        const auto& center = centers[i + 1];
        PrimitiveState increment;
        if (use_semenov) {
            increment = semenov_increments[i];
        } else {
            increment = cell_increment(centers[i], center, centers[i + 2]);
        }
        edges.push_back(reconstruct_cell_faces(i, center, increment, dt));
    }

    auto left = centers.front();
    auto right = centers.back();
    if (periodic) {
        left = edges.back().right;
        right = edges.front().left;
    }
    if (config.boundary.left.type == BoundaryType::Wall) {
        left = edges.front().left;
        left.velocity = -left.velocity;
    }
    if (config.boundary.right.type == BoundaryType::Wall) {
        right = edges.back().right;
        right.velocity = -right.velocity;
    }

    grid.flux(0) = riemann.compute_flux(left, edges.front().left);
    for (std::size_t face = 1; face < n; ++face) {
        grid.flux(face) = riemann.compute_flux(
            edges[face - 1].right,
            edges[face].left);
    }

    grid.flux(n) = riemann.compute_flux(edges.back().right, right);
}
