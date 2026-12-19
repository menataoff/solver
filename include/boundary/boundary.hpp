#pragma once
#include "state/state.hpp"

enum class BoundaryType { Fixed, Open, Wall, Periodic, Mixed};
enum class BoundaryField { Pressure, Density, Velocity };

struct BoundaryCondition {
    BoundaryType left_type = BoundaryType::Open;
    BoundaryType right_type = BoundaryType::Open;

    PrimitiveState left_boundary_state;
    double left_alpha = 0.0;
    double left_beta = 0.0;

    PrimitiveState right_boundary_state;
    double right_alpha = 0.0;
    double right_beta = 0.0;
};

