#include "state/state.hpp"

EnvironmentProperties env;

ConservativeState to_conservative(const PrimitiveState& state) {
    ConservativeState cs;
    cs.density = state.density;
    cs.momentum = state.density * state.velocity;
    cs.energy = state.pressure / (env.gamma - 1) + 0.5 * state.density * (state.velocity*state.velocity);
    return cs;
}

PrimitiveState to_primitive(const ConservativeState& state) {
    PrimitiveState ps;
    ps.density = state.density;
    ps.velocity = state.momentum / state.density;
    ps.pressure = (env.gamma - 1) * (state.energy - 0.5 * state.momentum * ps.velocity);
    return ps;
}
