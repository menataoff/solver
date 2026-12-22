#include "riemann_solver/riemann_solver.hpp"
#include "riemann_solver/waves.hpp"
#include "physics/physics.hpp"

#include <cmath>

static void add_jump(Flux& flux, PrimitiveState from, PrimitiveState to) {
    const auto a = physical_flux(from);
    const auto b = physical_flux(to);
    flux.mass_flux += b.mass_flux - a.mass_flux;
    flux.momentum_flux += b.momentum_flux - a.momentum_flux;
    flux.energy_flux += b.energy_flux - a.energy_flux;
}

// Учитываем только ту часть пути Ошера, где скорость характеристики отрицательна.
static void add_wave(Flux& flux, PrimitiveState from, PrimitiveState to, WaveDirection direction) {
    const double sign = direction == WaveDirection::Left ? -1 : 1;
    const double start = from.velocity + sign * sound_speed(from);
    const double end = to.velocity + sign * sound_speed(to);
    if (start >= 0 && end >= 0) return;
    if (start <= 0 && end <= 0) {
        add_jump(flux, from, to);
        return;
    }

    const auto sonic = sample_inside_rarefaction(direction == WaveDirection::Left ? from : to,
                                                 direction, 0);
    if (start < 0) add_jump(flux, from, sonic);
    else add_jump(flux, sonic, to);
}

// CHECK: RIEMANN_OSHER
Flux RiemannSolver::osher_flux(PrimitiveState left, PrimitiveState right) {
    if (has_vacuum(left, right)) return exact_flux(left, right);

    const double p = two_rarefaction_pressure_guess(left, right);
    const double rho_l = left.density * std::pow(p / left.pressure, 1 / env.gamma);
    const double rho_r = right.density * std::pow(p / right.pressure, 1 / env.gamma);
    const double a = std::sqrt(env.gamma * p / rho_l);
    const double u = left.velocity + 2 * (sound_speed(left) - a) / (env.gamma - 1);

    const PrimitiveState A{rho_l, u, p};
    const PrimitiveState B{rho_r, u, p};
    Flux flux = physical_flux(left);
    add_wave(flux, left, A, WaveDirection::Left);
    if (u < 0) add_jump(flux, A, B);
    add_wave(flux, B, right, WaveDirection::Right);
    return flux;
}
