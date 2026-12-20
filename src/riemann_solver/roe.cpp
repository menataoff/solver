#include "riemann_solver/riemann_solver.hpp"
#include "physics/physics.hpp"

#include <algorithm>
#include <cmath>

static double entropy_fix(double lambda, double lambda_l, double lambda_r) {
    double delta = 0.0;

    if (lambda_r > lambda_l)
        delta = std::max({0.0, lambda - lambda_l, lambda_r - lambda});

    if (std::abs(lambda) < delta)
        return (lambda * lambda + delta * delta) / (2.0 * delta);

    return std::abs(lambda);
}

Flux RiemannSolver::roe_flux(PrimitiveState left, PrimitiveState right) {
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
