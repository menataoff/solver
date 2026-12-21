#include "physics/physics.hpp"
#include "grid/grid_2d.hpp"

#include <cmath>

double internal_energy(PrimitiveState state) {
    return state.pressure / (state.density * (env.gamma - 1));
}

double kinetic_energy(PrimitiveState state) {
    return 0.5 * state.velocity * state.velocity;
}

double total_energy(PrimitiveState state) {
    return internal_energy(state) + kinetic_energy(state);
}

double sound_speed(PrimitiveState state) {
    return std::sqrt(env.gamma * state.pressure / state.density);
}

double total_entalpy(PrimitiveState state) {
    return total_energy(state) + state.pressure / state.density;
}

Flux physical_flux(PrimitiveState state) {
    Flux flux;
    flux.mass_flux = state.density * state.velocity;
    flux.momentum_flux = flux.mass_flux * state.velocity + state.pressure;
    flux.energy_flux = (state.density * total_energy(state) + state.pressure) * state.velocity;
    return flux;
}

double internal_energy(PrimitiveState2D state) {
    return state.pressure / (state.density * (env.gamma - 1));
}

double kinetic_energy(PrimitiveState2D state) {
    return 0.5 * (state.velocity_x * state.velocity_x + state.velocity_y * state.velocity_y);
}

double total_energy(PrimitiveState2D state) {
    return internal_energy(state) + kinetic_energy(state);
}

double sound_speed(PrimitiveState2D state) {
    return std::sqrt(env.gamma * state.pressure / state.density);
}

double total_entalpy(PrimitiveState2D state) {
    return total_energy(state) + state.pressure / state.density;
}

Flux2D_x isothermal_flux_x(PrimitiveState2D state) {
    Flux2D_x flux;
    flux.rho_u = state.density * state.velocity_x;
    flux.rho_u2_plus_p = flux.rho_u * state.velocity_x + state.pressure;
    flux.rho_uv = flux.rho_u * state.velocity_y;
    flux.energy_flux = 0.0;
    return flux;
}

Flux2D_x physical_flux_x(PrimitiveState2D state) {
    auto flux = isothermal_flux_x(state);
    flux.energy_flux = flux.rho_u * total_entalpy(state);
    return flux;
}

Flux2D_y isothermal_flux_y(PrimitiveState2D state) {
    Flux2D_y flux;
    flux.rho_v = state.density * state.velocity_y;
    flux.rho_uv = flux.rho_v * state.velocity_x;
    flux.rho_v2_plus_p = flux.rho_v * state.velocity_y + state.pressure;
    flux.energy_flux = 0.0;
    return flux;
}

Flux2D_y physical_flux_y(PrimitiveState2D state) {
    auto flux = isothermal_flux_y(state);
    flux.energy_flux = flux.rho_v * total_entalpy(state);
    return flux;
}

RoeBasis make_roe_basis(PrimitiveState left, PrimitiveState right) {
    const double left_weight = std::sqrt(left.density);
    const double right_weight = std::sqrt(right.density);
    const double weight_sum = left_weight + right_weight;

    const double velocity = (left_weight * left.velocity + right_weight * right.velocity)
                            / weight_sum;
    const double enthalpy = (left_weight * total_entalpy(left) + right_weight * total_entalpy(right))
                            / weight_sum;
    const double sound_speed = std::sqrt((env.gamma - 1.0) * (enthalpy - 0.5 * velocity * velocity));

    return {left_weight * right_weight, velocity, enthalpy, sound_speed};
}

//надо было сделать отдельную строктуру под характеристчиеские но уже поздно
std::array<double, 3> RoeBasis::to_characteristic(const ConservativeState& state) const {
    const double kinetic = 0.5 * velocity * velocity;
    const double acoustic_sum = (state.energy - velocity * state.momentum + kinetic * state.density)
                                / (enthalpy - kinetic);
    const double acoustic_difference = (state.momentum - velocity * state.density) / sound_speed;

    return {
        0.5 * (acoustic_sum - acoustic_difference),
        state.density - acoustic_sum,
        0.5 * (acoustic_sum + acoustic_difference),
    };
}

ConservativeState RoeBasis::from_characteristic(const std::array<double, 3>& waves) const {
    const double minus_wave = waves[0];
    const double contact_wave = waves[1];
    const double plus_wave = waves[2];

    return {
        minus_wave + contact_wave + plus_wave,
        (velocity - sound_speed) * minus_wave + velocity * contact_wave
            + (velocity + sound_speed) * plus_wave,
        (enthalpy - velocity * sound_speed) * minus_wave + 0.5 * velocity * velocity * contact_wave
            + (enthalpy + velocity * sound_speed) * plus_wave,
    };
}

Sources2D isothermal_sources(const Grid2D& grid, std::size_t i, std::size_t j) {
    const double rho = grid.node(i, j).density;
    Sources2D source;
    source.s_1 = rho * env.g_x;
    source.s_2 = rho * env.g_y;
    if (env.mu == 0) return source;

    // вязкость зависит от градиентов скорости, поэтому делим импульс на плотность каждого узла
    auto u = [&](std::size_t x, std::size_t y) {
        const auto& node = grid.node(x, y);
        return node.momentum_x / node.density;
    };
    auto v = [&](std::size_t x, std::size_t y) {
        const auto& node = grid.node(x, y);
        return node.momentum_y / node.density;
    };

    const double dx = grid.dx();
    const double dy = grid.dy();
    const double u_xx = (u(i+1,j) - 2*u(i,j) + u(i-1,j)) / (dx*dx);
    const double u_yy = (u(i,j+1) - 2*u(i,j) + u(i,j-1)) / (dy*dy);
    const double v_xx = (v(i+1,j) - 2*v(i,j) + v(i-1,j)) / (dx*dx);
    const double v_yy = (v(i,j+1) - 2*v(i,j) + v(i,j-1)) / (dy*dy);

    const double u_xy = (u(i+1,j+1) + u(i-1,j-1) - u(i+1,j-1) - u(i-1,j+1)) / (4*dx*dy);
    const double v_xy = (v(i+1,j+1) + v(i-1,j-1) - v(i+1,j-1) - v(i-1,j+1)) / (4*dx*dy);

    source.s_1 += env.mu * (4.0/3.0 * u_xx + u_yy + v_xy/3.0);
    source.s_2 += env.mu * (v_xx + 4.0/3.0 * v_yy + u_xy/3.0);
    return source;
}
