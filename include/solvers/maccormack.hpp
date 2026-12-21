#pragma once

#include "solvers/eulerian.hpp"

class MacCormackSolver : public EulerianSolver {
public:
    using EulerianSolver::EulerianSolver;

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;

private:
    void predictor(const Grid& old, double dt);
    void corrector(const Grid& old, double dt);
    void apply_viscosity(const Grid& old);
};