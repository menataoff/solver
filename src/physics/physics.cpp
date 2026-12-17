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

double sound_energy(PrimitiveState state) {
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
