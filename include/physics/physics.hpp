#pragma once

#include "state/state.hpp"

double internal_energy(PrimitiveState state);
double kinetic_energy(PrimitiveState state);
double total_energy(PrimitiveState state);
double sound_speed(PrimitiveState state);
double total_entalpy(PrimitiveState state);
Flux physical_flux(PrimitiveState state);