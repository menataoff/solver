#pragma once

#include "state/state.hpp"

#include <variant>

enum class WaveDirection { Left, Right };

struct ShockWave {
    double shock_speed;
};

struct RarefactionWave {
    double head_speed;
    double tail_speed;
};

using Wave = std::variant<ShockWave,RarefactionWave>;

struct RoeAverages {
    double density;
    double velocity;
    double enthalpy;
    double sound_speed;
};

RoeAverages roe_averages(PrimitiveState left, PrimitiveState right);

double outer_wave_speed(PrimitiveState state, double star_pressure,
                        WaveDirection direction);

double wave_function(double star_pressure, PrimitiveState state);
double wave_function_derivative(double star_pressure, PrimitiveState state);

bool has_vacuum(PrimitiveState left, PrimitiveState right);

double two_rarefaction_pressure_guess(PrimitiveState left, PrimitiveState right);

PrimitiveState sample_inside_rarefaction(PrimitiveState state, WaveDirection direction, double S);
