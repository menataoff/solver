#pragma once

#include "solvers/solver.hpp"

class GodunovSolver : public Solver {
public:
    explicit GodunovSolver(Config config);

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;
};