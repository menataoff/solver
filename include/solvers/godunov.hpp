#pragma once

#include "solvers/solver.hpp"

class GodunovSolver : public Solver {
public:
    using Solver::Solver;

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;
    Flux face_flux(PrimitiveState left, PrimitiveState right) const;
    virtual void compute_fluxes(double dt);
};
