#pragma once

#include "state/state.hpp"
#include "data_manager/config.hpp"

Flux hll_flux(PrimitiveState left, PrimitiveState right);

Flux hllc_flux(PrimitiveState left, PrimitiveState right);

Flux roe_flux(PrimitiveState left, PrimitiveState right);

Flux osher_flux(PrimitiveState left, PrimitiveState right);

Flux exact_flux(PrimitiveState left, PrimitiveState right, const SolverConfig& config);

Flux numerical_flux(PrimitiveState left, PrimitiveState right, const SolverConfig& config);