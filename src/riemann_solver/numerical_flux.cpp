#include "riemann_solver/numerical_flux.hpp"
#include "riemann_solver/riemann_solver.hpp"
#include "physics/physics.hpp"

#include <stdexcept>

Flux exact_flux(PrimitiveState left, PrimitiveState right, const SolverConfig& config) {
    RiemannSolver riemann;

    RiemannSolution solution = riemann.solve(left, right,
        config.max_iterations_pressure, config.epsilon_pressure);

    PrimitiveState state = riemann.sample(solution, 0.0);

    if (solution.vacuum && state.density == 0.0 && state.pressure == 0.0)
        return {0.0, 0.0, 0.0};

    if (!is_valid_state(state))
        throw std::runtime_error("Некорректное решение задачи Римана");

    return physical_flux(state);
}

Flux numerical_flux(PrimitiveState left, PrimitiveState right, const SolverConfig& config) {
    if (config.riemann_solver == "exact") return exact_flux(left, right, config);
    if (config.riemann_solver == "hll") return hll_flux(left, right);
    if (config.riemann_solver == "hllc") return hllc_flux(left, right);
    if (config.riemann_solver == "roe") return roe_flux(left, right);
    if (config.riemann_solver == "osher") return osher_flux(left, right);
    throw std::invalid_argument("Неизвестный численный поток");
}
