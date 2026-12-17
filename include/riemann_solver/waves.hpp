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

double wave_function(double star_pressure, PrimitiveState state);
double wave_function_derivative(double star_pressure, PrimitiveState state);
