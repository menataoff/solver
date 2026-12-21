#include "riemann_solver/waves.hpp"
#include "physics/physics.hpp"

#include <algorithm>
#include <cmath>


RoeAverages roe_averages(PrimitiveState left, PrimitiveState right) {

    double sqrt_l = std::sqrt(left.density);
    double sqrt_r = std::sqrt(right.density);

    double rho = sqrt_l * sqrt_r;

    double u = (sqrt_l * left.velocity + sqrt_r * right.velocity)
             / (sqrt_l + sqrt_r);

    double H = (sqrt_l * total_entalpy(left) + sqrt_r * total_entalpy(right))
             / (sqrt_l + sqrt_r);

    double a = std::sqrt((env.gamma - 1.0) * (H - 0.5 * u * u));

    return {rho, u, H, a};
}

double outer_wave_speed(PrimitiveState state, double star_pressure,
                        WaveDirection direction) {

    const double sigma = direction == WaveDirection::Right ? 1.0 : -1.0;

    const double gamma = env.gamma;

    double q = 1.0;

    if (star_pressure > state.pressure) {

        double ratio = star_pressure / state.pressure;

        q = std::sqrt(((gamma + 1) * ratio + gamma - 1) / (2 * gamma));
    }

    return state.velocity + sigma * sound_speed(state) * q;
}

double wave_function(double star_pressure, PrimitiveState state) {
    const double gamma = env.gamma;

    // УВ
    if (star_pressure > state.pressure) {
        double mass_flux = std::sqrt(0.5 * state.density * ((gamma + 1) * star_pressure + (gamma - 1) * state.pressure));
        return (star_pressure - state.pressure) / mass_flux;
    }

    // ВР
    double exponent = (gamma - 1) / (2 * gamma);
    return 2 * sound_speed(state) / (gamma - 1) * (std::pow(star_pressure / state.pressure, exponent) - 1);
}

// прозиводаня на КР
double wave_function_derivative(double star_pressure, PrimitiveState state) {
    const double gamma = env.gamma;

    if (star_pressure > state.pressure) {
        double A = 2 / ((gamma + 1) * state.density);
        double B = (gamma - 1) / (gamma + 1) * state.pressure;
        return std::sqrt(A / (star_pressure + B)) * (1 - (star_pressure - state.pressure) / (2 * (star_pressure + B)));
    }

    double exponent = -(gamma + 1) / (2 * gamma);
    return std::pow(star_pressure / state.pressure, exponent) / (state.density * sound_speed(state));
}

bool has_vacuum(PrimitiveState left, PrimitiveState right) {
    double gamma = env.gamma;
    double left_sound_speed = sound_speed(left);
    double right_sound_speed = sound_speed(right);
    double velocity_diff = right.velocity - left.velocity;
    return (velocity_diff >= 2 * (left_sound_speed + right_sound_speed) / (gamma - 1));
}

double two_rarefaction_pressure_guess(PrimitiveState left, PrimitiveState right) {
    double gamma = env.gamma;
    double z = (gamma - 1) / (2 * gamma);
    double a_l = sound_speed(left);
    double a_r = sound_speed(right);
    double numerator = a_l + a_r - ((gamma - 1) / 2) * (right.velocity - left.velocity);
    double denominator = a_l / std::pow(left.pressure, z) + a_r / std::pow(right.pressure, z);
    return std::pow(numerator / denominator, 1 / z);
}

PrimitiveState sample_inside_rarefaction(PrimitiveState state, WaveDirection direction, double S) {
    const double sigma = direction == WaveDirection::Left ? -1.0 : 1.0;
    const double gamma = env.gamma;
    const double a = sound_speed(state);

    // Внутри веера S = u ± a.
    PrimitiveState result;
    result.velocity = (2 * (S - sigma * a) + (gamma - 1) * state.velocity) / (gamma + 1);
    const double ratio = std::max(0.0, sigma * (S - result.velocity) / a); //защита от отрицательных значений у границы вакуума (мб появится например -0.000000001 в силу машинной точности)
    result.density = state.density * std::pow(ratio, 2 / (gamma - 1)); //давление и плотность выражаются через квадрат скорости звука = гамма*отношение давления к плотности
    result.pressure = state.pressure * std::pow(ratio, 2 * gamma / (gamma - 1));
    return result;
}
