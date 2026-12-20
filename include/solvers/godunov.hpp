#pragma once

#include "solvers/solver.hpp"
#include "riemann_solver/riemann_solver.hpp"

class GodunovSolver : public Solver {
public:
    using Solver::Solver;

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;
    virtual void compute_fluxes(double dt);

    RiemannSolver riemann{config.solver};
};
