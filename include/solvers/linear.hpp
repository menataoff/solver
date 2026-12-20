#pragma once

#include "solvers/solver.hpp"

class LinearSolver : public Solver {
public:
    using Solver::Solver;

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;
};
