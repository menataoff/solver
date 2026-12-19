#pragma once

#include "riemann_solver/riemann_solver.hpp"
#include "solvers/solver.hpp"

class GodunovSolver : public Solver {
public:
    explicit GodunovSolver(Config config);

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;

private:
    RiemannSolver riemann;
};
