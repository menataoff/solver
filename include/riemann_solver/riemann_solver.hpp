#pragma once

#include <cstddef>

#include "riemann_solution.hpp"
#include "state/state.hpp"
#include "waves.hpp"

class RiemannSolver {
public:
    RiemannSolver() = default;

    RiemannSolution solve(std::size_t max_iterations_pressure = 16);

    ~RiemannSolver() = default;
private:
    bool has_vacuum(PrimitiveState left, PrimitiveState right);
    double acoustic_pressure_guess(PrimitiveState left, PrimitiveState right);
    double two_rarefaction_pressure_guess(PrimitiveState left, PrimitiveState right);
    double two_shock_pressure_guess(PrimitiveState left, PrimitiveState right);
    double guessp(PrimitiveState left, PrimitiveState right);
};
