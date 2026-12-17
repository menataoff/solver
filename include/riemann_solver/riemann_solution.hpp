#pragma once

#include "state/state.hpp"
#include "wave_types.hpp"

struct RiemannSolution {
    PrimitiveState left_state;
    PrimitiveState right_state;

    PrimitiveState star_left_state;
    PrimitiveState star_right_state;

    Wave left_wave;
    Wave right_wave;

    bool vacuum;
};
