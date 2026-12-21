#pragma once

#include "state/state.hpp"

#include <array>
#include <cstddef>

class Grid2D;

double internal_energy(PrimitiveState state);
double kinetic_energy(PrimitiveState state);
double total_energy(PrimitiveState state);
double sound_speed(PrimitiveState state);
double total_entalpy(PrimitiveState state);
Flux physical_flux(PrimitiveState state);

double internal_energy(PrimitiveState2D state);
double kinetic_energy(PrimitiveState2D state);
double total_energy(PrimitiveState2D state);
double sound_speed(PrimitiveState2D state);
double total_entalpy(PrimitiveState2D state);
Flux2D_x physical_flux_x(PrimitiveState2D state);
Flux2D_y physical_flux_y(PrimitiveState2D state);

Flux2D_x isothermal_flux_x(PrimitiveState2D state);
Flux2D_y isothermal_flux_y(PrimitiveState2D state);
Sources2D isothermal_sources(const Grid2D& grid, std::size_t i, std::size_t j);
//вычисляет член со вторыми производными для вязкости в мак кормаке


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
