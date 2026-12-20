#include "riemann_solver/numerical_flux.hpp"
#include "riemann_solver/riemann_solver.hpp"
#include "physics/physics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

Flux hll_flux(PrimitiveState left, PrimitiveState right) {

    double a_l = sound_speed(left);
    double a_r = sound_speed(right);

    double s_l = std::min(left.velocity - a_l, right.velocity - a_r);

    double s_r = std::max(left.velocity + a_l, right.velocity + a_r);

    Flux f_l = physical_flux(left);
    Flux f_r = physical_flux(right);

    if (s_l >= 0)
        return f_l;

    if (s_r <= 0)
        return f_r;
    
    ConservativeState u_l = to_conservative(left);
    ConservativeState u_r = to_conservative(right);

    Flux flux;

    flux.mass_flux = (s_r * f_l.mass_flux - s_l * f_r.mass_flux
        + s_l * s_r * (u_r.density - u_l.density)) / (s_r - s_l);

    flux.momentum_flux = (s_r * f_l.momentum_flux - s_l * f_r.momentum_flux
        + s_l * s_r * (u_r.momentum - u_l.momentum)) / (s_r - s_l);

    flux.energy_flux = (s_r * f_l.energy_flux - s_l * f_r.energy_flux
        + s_l * s_r * (u_r.energy - u_l.energy)) / (s_r - s_l);

    return flux;
}


Flux hllc_flux(PrimitiveState left, PrimitiveState right) {

    double a_l = sound_speed(left);
    double a_r = sound_speed(right);

    double s_l = std::min(left.velocity - a_l, right.velocity - a_r);
    double s_r = std::max(left.velocity + a_l, right.velocity + a_r);

    Flux f_l = physical_flux(left);
    Flux f_r = physical_flux(right);

    if (s_l >= 0)
        return f_l;

    if (s_r <= 0)
        return f_r;

    double A_l = left.density * (s_l - left.velocity);
    double A_r = right.density * (s_r - right.velocity);

    double s_star = (right.pressure - left.pressure
        + A_l * left.velocity - A_r * right.velocity)
        / (A_l - A_r);

    PrimitiveState state = left;
    Flux flux = f_l;
    double s = s_l;
    double A = A_l;

    if (s_star < 0) {

        state = right;
        flux = f_r;
        s = s_r;
        A = A_r;
    }

    ConservativeState U = to_conservative(state);

    double p_star = state.pressure + A * (s_star - state.velocity);

    ConservativeState U_star;

    U_star.density = A / (s - s_star);

    U_star.momentum = U_star.density * s_star;

    U_star.energy = (U.energy * (s - state.velocity)
        + p_star * s_star - state.pressure * state.velocity)
        / (s - s_star);

    flux.mass_flux += s * (U_star.density - U.density);

    flux.momentum_flux += s * (U_star.momentum - U.momentum);

    flux.energy_flux += s * (U_star.energy - U.energy);

    return flux;
}

static double entropy_fix(double lambda, double lambda_l, double lambda_r) {/* #энтропийная добавка для метода роя */

    double delta = 0.0;

    if (lambda_r > lambda_l)
        delta = std::max({0.0, lambda - lambda_l, lambda_r - lambda});

    if (std::abs(lambda) < delta)
        return (lambda * lambda + delta * delta) / (2.0 * delta);

    return std::abs(lambda);
}



Flux roe_flux(PrimitiveState left, PrimitiveState right)
{
    double sqrt_l = std::sqrt(left.density);
    double sqrt_r = std::sqrt(right.density);

    double rho = sqrt_l * sqrt_r;

    double u = (sqrt_l * left.velocity + sqrt_r * right.velocity)
             / (sqrt_l + sqrt_r);

    double H = (sqrt_l * total_entalpy(left) + sqrt_r * total_entalpy(right))
             / (sqrt_l + sqrt_r);

    double a = std::sqrt((env.gamma - 1.0) * (H - 0.5 * u * u));

    double lambda_1 = u - a;
    double lambda_2 = u;
    double lambda_3 = u + a;

    double drho = right.density - left.density;
    double du = right.velocity - left.velocity;
    double dp = right.pressure - left.pressure;

    double alpha_1 = (dp - rho * a * du) / (2.0 * a * a);
    double alpha_2 = drho - dp / (a * a);
    double alpha_3 = (dp + rho * a * du) / (2.0 * a * a);

    double a_l = sound_speed(left);
    double a_r = sound_speed(right);

    double abs_lambda_1 = entropy_fix(lambda_1, left.velocity - a_l, right.velocity - a_r);
    double abs_lambda_2 = std::abs(lambda_2);
    double abs_lambda_3 = entropy_fix(lambda_3, left.velocity + a_l, right.velocity + a_r);

    double d_1 = abs_lambda_1 * alpha_1;
    double d_2 = abs_lambda_2 * alpha_2;
    double d_3 = abs_lambda_3 * alpha_3;

    Flux f_l = physical_flux(left);
    Flux f_r = physical_flux(right);

    Flux flux;

    flux.mass_flux = 0.5 * (f_l.mass_flux + f_r.mass_flux
                   - d_1 - d_2 - d_3);

    flux.momentum_flux = 0.5 * (f_l.momentum_flux + f_r.momentum_flux
                       - d_1 * (u - a) - d_2 * u - d_3 * (u + a));

    flux.energy_flux = 0.5 * (f_l.energy_flux + f_r.energy_flux
                     - d_1 * (H - u * a) - d_2 * 0.5 * u * u
                     - d_3 * (H + u * a));

    return flux;
}

Flux osher_flux(PrimitiveState left, PrimitiveState right)
{
    double gamma = env.gamma;

    double a_l = sound_speed(left);
    double a_r = sound_speed(right);

    double z = (gamma - 1.0) / (2.0 * gamma);

    double num = a_l + a_r
               - 0.5 * (gamma - 1.0) * (right.velocity - left.velocity);

    double den = a_l / std::pow(left.pressure, z)
               + a_r / std::pow(right.pressure, z);

    double p_star = std::pow(num / den, 1.0 / z);

    double rho_a = left.density * std::pow(p_star / left.pressure, 1.0 / gamma);
    double rho_b = right.density * std::pow(p_star / right.pressure, 1.0 / gamma);

    double a_a = a_l * std::pow(p_star / left.pressure, z);
    double a_b = a_r * std::pow(p_star / right.pressure, z);

    double u_star = left.velocity + 2.0 / (gamma - 1.0) * (a_l - a_a);

    PrimitiveState A = {rho_a, u_star, p_star};
    PrimitiveState B = {rho_b, u_star, p_star};

    Flux f_l = physical_flux(left);
    Flux f_r = physical_flux(right);
    Flux f_a = physical_flux(A);
    Flux f_b = physical_flux(B);

    Flux flux = f_l;

    double lambda_l = left.velocity - a_l;
    double lambda_a = u_star - a_a;

    if (lambda_l <= 0.0 && lambda_a <= 0.0)
    {
        flux = f_a;
    }

    else if (lambda_l * lambda_a < 0.0)
    {
        double a_s = (2.0 * a_l + (gamma - 1.0) * left.velocity)
                   / (gamma + 1.0);

        double rho_s = left.density * std::pow(a_s / a_l, 2.0 / (gamma - 1.0));
        double p_s = left.pressure * std::pow(a_s / a_l, 1.0 / z);

        PrimitiveState S = {rho_s, a_s, p_s};

        Flux f_s = physical_flux(S);

        if (lambda_l < 0.0)
        {
            flux = f_s;
        }

        else
        {
            flux.mass_flux += f_a.mass_flux - f_s.mass_flux;
            flux.momentum_flux += f_a.momentum_flux - f_s.momentum_flux;
            flux.energy_flux += f_a.energy_flux - f_s.energy_flux;
        }
    }

        if (u_star < 0.0)
        {
            flux.mass_flux += f_b.mass_flux - f_a.mass_flux;
            flux.momentum_flux += f_b.momentum_flux - f_a.momentum_flux;
            flux.energy_flux += f_b.energy_flux - f_a.energy_flux;
        }

        double lambda_b = u_star + a_b;
        double lambda_r = right.velocity + a_r;

        if (lambda_b <= 0.0 && lambda_r <= 0.0)
        {
            flux.mass_flux += f_r.mass_flux - f_b.mass_flux;
            flux.momentum_flux += f_r.momentum_flux - f_b.momentum_flux;
            flux.energy_flux += f_r.energy_flux - f_b.energy_flux;
        }
        else if (lambda_b * lambda_r < 0.0)
        {
            double a_s = (2.0 * a_r - (gamma - 1.0) * right.velocity)
                    / (gamma + 1.0);

            double rho_s = right.density * std::pow(a_s / a_r, 2.0 / (gamma - 1.0));
            double p_s = right.pressure * std::pow(a_s / a_r, 1.0 / z);

            PrimitiveState S = {rho_s, -a_s, p_s};

            Flux f_s = physical_flux(S);

            if (lambda_b < 0.0)
            {
                flux.mass_flux += f_s.mass_flux - f_b.mass_flux;
                flux.momentum_flux += f_s.momentum_flux - f_b.momentum_flux;
                flux.energy_flux += f_s.energy_flux - f_b.energy_flux;
            }
            else
            {
                flux.mass_flux += f_r.mass_flux - f_s.mass_flux;
                flux.momentum_flux += f_r.momentum_flux - f_s.momentum_flux;
                flux.energy_flux += f_r.energy_flux - f_s.energy_flux;
            }
        }

        return flux;
    }


Flux exact_flux(PrimitiveState left, PrimitiveState right, const SolverConfig& config) {

    RiemannSolver riemann;

    RiemannSolution solution = riemann.solve(left, right,
        config.max_iterations_pressure, config.epsilon_pressure);

    PrimitiveState state = riemann.sample(solution, 0.0);

    if (solution.vacuum && state.density == 0.0 && state.pressure == 0.0)
        return {0.0, 0.0, 0.0};

    if (!std::isfinite(state.density) || state.density <= 0 ||
        !std::isfinite(state.velocity) ||
        !std::isfinite(state.pressure) || state.pressure <= 0)
        throw std::runtime_error("Некорректное решение задачи Римана");

    return physical_flux(state);
}


Flux numerical_flux(PrimitiveState left, PrimitiveState right, const SolverConfig& config) {

    if (config.riemann_solver == "hll")
        return hll_flux(left, right);

    if (config.riemann_solver == "hllc")
        return hllc_flux(left, right);

    if (config.riemann_solver == "roe")
        return roe_flux(left, right);

    if (config.riemann_solver == "osher")
        return osher_flux(left, right);

    return exact_flux(left, right, config);
}
    
    
    

