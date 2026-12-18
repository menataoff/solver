#pragma once

#include <cstddef>

#include "state/state.hpp"
#include "waves.hpp"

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
    RiemannSolver() = default;

    RiemannSolution solve(PrimitiveState left, PrimitiveState right, std::size_t max_iterations_pressure = 16, double epsilon_pressure = 1e-6);
    PrimitiveState sample(const RiemannSolution& solution, double S);

    ~RiemannSolver() = default;
private:
    bool has_vacuum(PrimitiveState left, PrimitiveState right);
    double acoustic_pressure_guess(PrimitiveState left, PrimitiveState right);
    double two_rarefaction_pressure_guess(PrimitiveState left, PrimitiveState right);
    double two_shock_pressure_guess(PrimitiveState left, PrimitiveState right);
    double guessp(PrimitiveState left, PrimitiveState right);
    double find_star_pressure(PrimitiveState left, PrimitiveState right, std::size_t max_iterations_pressure, double epsilon_pressure); 
    double find_star_velocity(double star_pressure, PrimitiveState left, PrimitiveState right);
    double find_star_density(double star_pressure, PrimitiveState state);
    Wave find_wave(PrimitiveState state, PrimitiveState star_state, WaveDirection direction);
    PrimitiveState sample_inside_rarefaction(PrimitiveState state, WaveDirection direction, double S);
};
