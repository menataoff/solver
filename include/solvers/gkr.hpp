#pragma once

#include "solvers/kolgan.hpp"

class GkrSolver : public KolganSolver {
public:
    using KolganSolver::KolganSolver;

protected:
    CellFaceStates reconstruct_cell_faces(
        std::size_t cell_index,
        const PrimitiveState& center,
        const PrimitiveState& increment,
        double dt) const override;
};
