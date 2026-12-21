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
//уравнение баланса в дивергентной форме dU/dt + dF/dx = 0
ConservativeState balance(const ConservativeState& old, const Flux& left, const Flux& right, double dt_dx) {
    return {
        old.density - dt_dx * (right.mass_flux - left.mass_flux),
        old.momentum - dt_dx * (right.momentum_flux - left.momentum_flux),
        old.energy - dt_dx * (right.energy_flux - left.energy_flux)
    };
}

ConservativeState2D to_conservative(const PrimitiveState2D& state) {
    ConservativeState2D cs;
    cs.density = state.density;
    cs.momentum_x = state.density * state.velocity_x;
    cs.momentum_y = state.density * state.velocity_y;
    cs.energy = state.pressure / (env.gamma - 1)
              + 0.5 * (cs.momentum_x * state.velocity_x + cs.momentum_y * state.velocity_y);
    return cs;
}
//тут все из адиабаты а не изотермы
PrimitiveState2D to_primitive(const ConservativeState2D& state) {
    PrimitiveState2D ps;
    ps.density = state.density;
    ps.velocity_x = state.momentum_x / state.density;
    ps.velocity_y = state.momentum_y / state.density;
    const double kinetic = 0.5 * (state.momentum_x * ps.velocity_x + state.momentum_y * ps.velocity_y);
    ps.pressure = (env.gamma - 1) * (state.energy - kinetic);
    return ps;
}

bool is_valid_state(const PrimitiveState2D& state) {
    return std::isfinite(state.density) && state.density > 0
        && std::isfinite(state.velocity_x) && std::isfinite(state.velocity_y)
        && std::isfinite(state.pressure) && state.pressure > 0;
}
//уравнение баланса в дивергентной форме dU/dt + dF/x + dG/dy = 0 + истоничик
ConservativeState2D balance(const ConservativeState2D& old,
                            const Flux2D_x& left, const Flux2D_x& right,
                            const Flux2D_y& bottom, const Flux2D_y& top,
                            double dt, double dx, double dy,
                            const Sources2D& source) {
    const double dt_dx = dt / dx;
    const double dt_dy = dt / dy;

    return {
        old.density - dt_dx * (right.rho_u - left.rho_u)
                    - dt_dy * (top.rho_v - bottom.rho_v) + dt * source.s_0,
        old.momentum_x - dt_dx * (right.rho_u2_plus_p - left.rho_u2_plus_p)
                       - dt_dy * (top.rho_uv - bottom.rho_uv) + dt * source.s_1,
        old.momentum_y - dt_dx * (right.rho_uv - left.rho_uv)
                       - dt_dy * (top.rho_v2_plus_p - bottom.rho_v2_plus_p) + dt * source.s_2,
        old.energy - dt_dx * (right.energy_flux - left.energy_flux)
                   - dt_dy * (top.energy_flux - bottom.energy_flux) + dt * source.s_3
    };
} //обновляет консервативные переменные через потоки, получено из дивергентной формы закона сохранения

PrimitiveState2D to_isothermal(const ConservativeState2D& state,double c) {
    PrimitiveState2D ps;

    ps.density = state.density;
    ps.velocity_x = state.momentum_x / state.density;
    ps.velocity_y = state.momentum_y / state.density;
    ps.pressure = c * c * state.density;

    return ps;
}
