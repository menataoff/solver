#pragma once

#include "reconstruction/kolgan.hpp"
#include "solvers/godunov.hpp"

#include <cstddef>

class KolganSolver : public GodunovSolver {
public:
    using GodunovSolver::GodunovSolver;

protected:
    void compute_fluxes(double dt) override;
    virtual reconstruction::CellFaceStates reconstruct_cell_faces(
        std::size_t cell_index,
        const PrimitiveState& center,
        const PrimitiveState& increment,
        double dt) const;
};
