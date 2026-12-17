#include "riemann_solver/riemann_solver.hpp"
#include "physics/physics.hpp"
#include "state/state.hpp"

#include <cmath>
#include <algorithm>

bool RiemannSolver::has_vacuum(PrimitiveState left, PrimitiveState right) {
    double gamma = env.gamma;
    double left_sound_speed = sound_speed(left);
    double right_sound_speed = sound_speed(right);
    double velocity_diff = right.velocity - left.velocity;
    return (velocity_diff >= 2 * (left_sound_speed + right_sound_speed) / (gamma - 1));
}

double RiemannSolver::acoustic_pressure_guess(PrimitiveState left, PrimitiveState right) {
    double a_l = sound_speed(left);
    double a_r = sound_speed(right);
    double Z_l = left.density * a_l;
    double Z_r = right.density * a_r;
    double numerator = left.pressure*Z_r + right.pressure*Z_l + (left.velocity - right.velocity) * Z_l * Z_r;
    double denominator = Z_l + Z_r;
    return numerator/denominator;
}

double RiemannSolver::two_rarefaction_pressure_guess(PrimitiveState left, PrimitiveState right) {
    double gamma = env.gamma;
    double z = (gamma - 1) / (2 * gamma);
    double a_l = sound_speed(left);
    double a_r = sound_speed(right);
    double numerator = a_l + a_r - ((gamma - 1) / 2) * (right.velocity - left.velocity);
    double denominator = a_l / std::pow(left.pressure, z) + a_r / std::pow(right.pressure, z);
    return std::pow(numerator / denominator, 1 / z);
}

double RiemannSolver::two_shock_pressure_guess(PrimitiveState left, PrimitiveState right) {
    double gamma = env.gamma;
    double p_help = acoustic_pressure_guess(left, right);
    double m_l = std::sqrt((left.density / 2) * ((gamma + 1)*p_help + (gamma - 1) * left.pressure));
    double m_r = std::sqrt((right.density / 2) * ((gamma + 1)*p_help + (gamma - 1) * right.pressure));
    double numerator = (m_l * m_r * (left.velocity - right.velocity) + m_r*left.pressure + m_l*right.pressure);
    double denominator = m_l + m_r;
    return numerator / denominator;
}

double RiemannSolver::guessp(PrimitiveState left, PrimitiveState right) { // Начальное приближение для метода Ньютона
    double p_min = std::min(left.pressure, right.pressure);
    double p_max = std::max(left.pressure, right.pressure);
    double p_lin = acoustic_pressure_guess(left, right);
    if (p_max / p_min <= 2 && p_min <= p_lin && p_lin <= p_max) {
        return p_lin;
    } else if (p_lin < p_min) {
        return two_rarefaction_pressure_guess(left, right);
    }
    return two_shock_pressure_guess(left, right);
}