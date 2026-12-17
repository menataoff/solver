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

double RiemannSolver::find_star_pressure(PrimitiveState left, PrimitiveState right, std::size_t max_iterations_pressure, double epsilon_pressure) {

    auto F = [](double p_star, PrimitiveState left, PrimitiveState right) { return wave_function(p_star, left) + wave_function(p_star, right) + right.velocity - left.velocity; };
    auto F_derivative = [](double p_star, PrimitiveState left, PrimitiveState right) { return wave_function_derivative(p_star, left) + wave_function_derivative(p_star, right); };

    double p_old = guessp(left, right);
    for (std::size_t iter = 0; iter < max_iterations_pressure; ++iter) {
        double p_new = p_old - F(p_old, left, right) / F_derivative(p_old, left, right);
        if (p_new <= 0) {
            p_old = two_rarefaction_pressure_guess(left, right);
            continue;
        }

        double error = 2 * std::abs(p_new - p_old) / (p_new + p_old);
        if (error < epsilon_pressure) {
            return p_new;
        }
        p_old = p_new;
    }

    return p_old;
}

double RiemannSolver::find_star_velocity(double star_pressure, PrimitiveState left, PrimitiveState right) {
    return 0.5 * (right.velocity + left.velocity + wave_function(star_pressure, right) - wave_function(star_pressure, left));
}

double RiemannSolver::find_star_density(double star_pressure, PrimitiveState state) {
    const double ratio = star_pressure / state.pressure;

    // УВ звездное давление больше давления состояния, то есть за волной давление больше
    if (star_pressure > state.pressure) {
        const double beta = (env.gamma - 1) / (env.gamma + 1);
        return state.density * (ratio + beta) / (1 + beta * ratio); // из адиабаты гюгонио
    }

    return state.density * std::pow(ratio, 1.0 / env.gamma); // из обычной адиабаты
}

Wave RiemannSolver::find_wave(PrimitiveState state, PrimitiveState star_state, WaveDirection direction) {
    const double sigma = (direction == WaveDirection::Right) ? 1.0 : -1.0; //-1 - левая, 1 - правая
    const double gamma = env.gamma;
    if (star_state.pressure > state.pressure) { // УВ
        ShockWave wave;
        double shock_speed = state.velocity + sigma*sound_speed(state)*std::sqrt(((gamma + 1) * (star_state.pressure / state.pressure) + gamma - 1) / (2*gamma));
        wave.shock_speed = shock_speed;
        return wave;
    } 
    RarefactionWave wave;
    double head_speed = state.velocity + sigma*sound_speed(state);
    double tail_speed = star_state.velocity + sigma*sound_speed(star_state);
    wave.head_speed = head_speed;
    wave.tail_speed = tail_speed;
    return wave;
}