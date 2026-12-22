#pragma once

#include "solvers/eulerian.hpp"

class MacCormackSolver : public EulerianSolver {
public:
    using EulerianSolver::EulerianSolver;

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;

private:
    Flux flux(const ConservativeState& state) const;
    void compute_fluxes(bool forward);
    void predictor(double dt);
    void corrector(const Grid& old, double dt);
    void apply_viscosity(const Grid& old);

    bool forward = true;
    bool warned_pressure = false;
};
