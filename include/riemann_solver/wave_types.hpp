#pragma once

#include "state.hpp"

#include <variant>

struct ShockWave {
    double shock_speed;
};

struct RarefactionWave {
    double head_speed;
    double tail_speed;
};

using Wave = std::variant<ShockWave,RarefactionWave>;

double wave_function(double star_pressure, PrimitiveState state);

