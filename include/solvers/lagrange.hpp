#pragma once

#include "solvers/solver.hpp"
#include "grid/lagrange_grid.hpp"

class LagrangeSolver : public Solver {
public:
    explicit LagrangeSolver(Config config);

protected:
    LagrangeGrid grid;
    void apply_boundary() override; // также после расчёта скоростей перед перемещением узлов

private:
    double face(std::size_t index) const override;
    PrimitiveState cell_solution(std::size_t index) const override;
};
