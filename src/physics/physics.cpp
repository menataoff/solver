#include "physics/physics.hpp"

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
