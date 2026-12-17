#pragma once
#include "state/state.hpp"

enum class BoundaryType { Fixed, Open, Wall, Periodic, Mixed};
enum class BoundaryField { Pressure, Density, Velocity };

struct BoundaryCondition {
    BoundaryType left_type = BoundaryType::Open;
    BoundaryType right_type = BoundaryType::Open;

    PrimitiveState boundary_state;
    double alpha = 0.0;
    double beta = 0.0;
};

