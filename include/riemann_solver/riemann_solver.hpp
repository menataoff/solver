#pragma once

#include <cstddef>
#include <utility>

#include "state/state.hpp"
#include "waves.hpp"

struct SolverConfig;

enum class WaveEstimate;

struct RiemannSolution {
    PrimitiveState left_state;
    PrimitiveState right_state;

    PrimitiveState star_left_state;
    PrimitiveState star_right_state;

    Wave left_wave;
    Wave right_wave;

    bool vacuum;
};

class RiemannSolver {
public:
    explicit RiemannSolver(const SolverConfig& config);

    RiemannSolution solve(PrimitiveState left, PrimitiveState right);
    PrimitiveState sample(const RiemannSolution& solution, double S);
    Flux compute_flux(PrimitiveState left, PrimitiveState right);

private:
    enum class Method { Exact, Hll, Hllc, Roe, Osher };
    Method method = Method::Exact;
    WaveEstimate estimate;

    std::size_t max_iterations;
    double tolerance;

    std::pair<double, double> wave_speeds(PrimitiveState left, PrimitiveState right);

    Flux exact_flux(PrimitiveState left, PrimitiveState right);
    Flux hll_flux(PrimitiveState left, PrimitiveState right);
    Flux hllc_flux(PrimitiveState left, PrimitiveState right);
    Flux roe_flux(PrimitiveState left, PrimitiveState right);
    Flux osher_flux(PrimitiveState left, PrimitiveState right);

    double acoustic_pressure_guess(PrimitiveState left, PrimitiveState right);
    double two_shock_pressure_guess(PrimitiveState left, PrimitiveState right);
    double guessp(PrimitiveState left, PrimitiveState right);
    double find_star_pressure(PrimitiveState left, PrimitiveState right);
    double find_star_velocity(double star_pressure, PrimitiveState left, PrimitiveState right);
    double find_star_density(double star_pressure, PrimitiveState state);
    Wave find_wave(PrimitiveState state, PrimitiveState star_state, WaveDirection direction);
};
