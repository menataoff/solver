#pragma once

#include "solvers/godunov.hpp"

#include <cstddef>

class KolganSolver : public GodunovSolver {
public:
    using GodunovSolver::GodunovSolver;

protected:
    struct CellFaceStates {
        PrimitiveState left;
        PrimitiveState right;
    };

    static CellFaceStates face_states(const PrimitiveState& center, const PrimitiveState& increment);
    void compute_fluxes(double dt) override;
    virtual CellFaceStates reconstruct_cell_faces(
        std::size_t cell_index,
        const PrimitiveState& center,
        const PrimitiveState& increment,
        double dt) const;
};
