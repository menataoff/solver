#pragma once

#include "riemann_solver/riemann_solver.hpp"
#include "solvers/solver.hpp"

class GodunovSolver : public Solver {
public:
    explicit GodunovSolver(Config config);

protected:
    GodunovSolver(Config config, const char* expected_scheme);
    double stable_dt() const override;
    void update_grid(double dt) override;
    //обычный поток с проверками
    Flux godunov_flux(PrimitiveState left, PrimitiveState right);
    //для колгана
    virtual void compute_fluxes(double dt);

private:
    RiemannSolver riemann;
};
