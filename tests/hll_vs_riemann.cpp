#include <chrono>
#include <iostream>

#include "data_manager/config.hpp"
#include "riemann_solver/riemann_solver.hpp"

double measure(const std::string& method) {
    SolverConfig config;
    config.riemann_solver = method;
    config.wave_speeds = WaveEstimate::Einfeldt;
    RiemannSolver solver(config);
    PrimitiveState left{1, 0, 1};
    PrimitiveState right{0.125, 0, 0.1};

    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    for (int i = 0; i < 1000000; ++i) {
        double mass = solver.compute_flux(left, right).mass_flux;
    }
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

int main() {
    const double exact = measure("exact");
    const double hll = measure("hll");

    std::cout << "точный: " << exact << " мс\n";
    std::cout << "HLL " << hll << " мс\n";
    std::cout << "Ускорение " << exact / hll << " раз\n";
}
