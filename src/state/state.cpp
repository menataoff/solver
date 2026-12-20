#include "state/state.hpp"
#include <cmath>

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


bool is_valid_state(const PrimitiveState& state) {
    return std::isfinite(state.density) && state.density > 0
        && std::isfinite(state.velocity)
        && std::isfinite(state.pressure) && state.pressure > 0;
}

ConservativeState balance(const ConservativeState& old, const Flux& left, const Flux& right, double dt_dx) {
    return {
        old.density - dt_dx * (right.mass_flux - left.mass_flux),
        old.momentum - dt_dx * (right.momentum_flux - left.momentum_flux),
        old.energy - dt_dx * (right.energy_flux - left.energy_flux)
    };
}
