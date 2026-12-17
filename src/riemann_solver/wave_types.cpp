#include "riemann_solver/wave_types.hpp"
#include "physics/physics.hpp"

#include <cmath>

double wave_function(double star_pressure, PrimitiveState state) {
    const double gamma = env.gamma;

    // УВ
    if (star_pressure > state.pressure) {
        double mass_flux = std::sqrt(0.5 * state.density *
            ((gamma + 1) * star_pressure + (gamma - 1) * state.pressure));
        return (star_pressure - state.pressure) / mass_flux;
    }

    // ВР
    double exponent = (gamma - 1) / (2 * gamma);
    return 2 * sound_speed(state) / (gamma - 1) *
        (std::pow(star_pressure / state.pressure, exponent) - 1);
}

// прозиводаня на КР
double wave_function_derivative(double star_pressure, PrimitiveState state) {
    const double gamma = env.gamma;

    if (star_pressure > state.pressure) {
        double A = 2 / ((gamma + 1) * state.density);
        double B = (gamma - 1) / (gamma + 1) * state.pressure;
        return std::sqrt(A / (star_pressure + B)) *
            (1 - (star_pressure - state.pressure) / (2 * (star_pressure + B)));
    }

    double exponent = -(gamma + 1) / (2 * gamma);
    return std::pow(star_pressure / state.pressure, exponent) /
        (state.density * sound_speed(state));
}
