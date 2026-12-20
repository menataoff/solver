#pragma once

#include "solvers/eulerian.hpp"
#include "riemann_solver/riemann_solver.hpp"

class GodunovSolver : public EulerianSolver {
public:
    using EulerianSolver::EulerianSolver;

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;
    virtual void compute_fluxes(double dt);

    RiemannSolver riemann{config.solver};
};
