#pragma once

#include "solvers/solver.hpp"
#include "grid/grid.hpp"

class EulerianSolver : public Solver {
public:
    explicit EulerianSolver(Config config);

protected:
    void apply_boundary() override;

    Grid grid;

private:
    ConservativeState cell_state(PrimitiveState state) const;
    double face(std::size_t index) const override;
    PrimitiveState cell_solution(std::size_t index) const override;
};
