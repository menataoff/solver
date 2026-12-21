#pragma once

#include "solvers/eulerian.hpp"
#include "grid/grid_2d.hpp"

class MacCormackSolver : public EulerianSolver {
public:
    using EulerianSolver::EulerianSolver;

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;

private:
    void predictor(const Grid2D& old, double dt);
    void corrector(const Grid2D& old, double dt);
    void apply_viscosity(const Grid& old);
};