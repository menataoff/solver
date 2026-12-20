#pragma once

#include "solvers/eulerian.hpp"

class LinearSolver : public EulerianSolver {
public:
    using EulerianSolver::EulerianSolver;

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;
};
