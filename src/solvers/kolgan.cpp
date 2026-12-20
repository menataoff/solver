#include "solvers/kolgan.hpp"
#include "reconstruction/kolgan.hpp"
#include "reconstruction/semenov.hpp"

#include <vector>
#include <utility>

KolganSolver::KolganSolver(Config config)
    : KolganSolver(std::move(config), "kolgan") {}

KolganSolver::KolganSolver(Config config, const char* expected_scheme)
    : GodunovSolver(std::move(config), expected_scheme) {}

reconstruction::CellFaceStates KolganSolver::reconstruct_cell_faces(
    std::size_t /*cell_index*/,
    const PrimitiveState& center,
    const PrimitiveState& increment,
    double /*dt*/) const {
    return reconstruction::kolgan_face_states(center, increment);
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

    //реконструкция семенова///////////////////////////////////
    const bool use_semenov = config.solver.reconstruction == "semenov_sequential";
    std::vector<PrimitiveState> semenov_increments;

    if (use_semenov) {
        const bool periodic = config.boundary.left.type == BoundaryType::Periodic;
        semenov_increments = reconstruction::semenov_sequential_increments(centers, periodic);
    }
    /////////////////////////////////////////////////////////////////

    std::vector<reconstruction::CellFaceStates> edges;
    edges.reserve(n);

    for (std::size_t i = 0; i < n; ++i) {
        const auto& center = centers[i + 1];
        PrimitiveState increment;
        if (use_semenov) {
            increment = semenov_increments[i];
        } else {
            increment = reconstruction::kolgan_increment(
                centers[i], center, centers[i + 2]);
        }
        edges.push_back(reconstruct_cell_faces(i, center, increment, dt));
    }

    grid.flux(0) = godunov_flux(centers[0], centers[1]);

    for (std::size_t face = 1; face < n; ++face) {
        grid.flux(face) = godunov_flux(
            edges[face - 1].right,
            edges[face].left);
    }

    grid.flux(n) = godunov_flux(centers[n], centers[n + 1]);
}