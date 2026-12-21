#pragma once

#include "state/state.hpp"

#include <array>

double internal_energy(PrimitiveState state);
double kinetic_energy(PrimitiveState state);
double total_energy(PrimitiveState state);
double sound_speed(PrimitiveState state);
double total_entalpy(PrimitiveState state);
Flux physical_flux(PrimitiveState state);

struct RoeBasis {
    double density;
    double velocity;
    double enthalpy;
    double sound_speed;

    // Компоненты соответствуют скоростям u - a, u и u + a.
    std::array<double, 3> to_characteristic(const ConservativeState& state) const;
    ConservativeState from_characteristic(const std::array<double, 3>& waves) const;
};

RoeBasis make_roe_basis(PrimitiveState left, PrimitiveState right);
