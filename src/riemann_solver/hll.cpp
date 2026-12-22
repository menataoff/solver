#include "riemann_solver/riemann_solver.hpp"
#include "physics/physics.hpp"
#include "data_manager/config.hpp"

#include <algorithm>
#include <utility>

std::pair<double, double> RiemannSolver::wave_speeds(
    PrimitiveState left, PrimitiveState right) {

    if (estimate == WaveEstimate::Toro) {

        double p_star = acoustic_pressure_guess(left, right);

        return {outer_wave_speed(left, p_star, WaveDirection::Left),
                outer_wave_speed(right, p_star, WaveDirection::Right)};
    }

    double a_l = sound_speed(left);
    double a_r = sound_speed(right);

    if (estimate == WaveEstimate::Einfeldt) {

        const auto roe = roe_averages(left, right);

        return {std::min(left.velocity - a_l, roe.velocity - roe.sound_speed),
                std::max(right.velocity + a_r, roe.velocity + roe.sound_speed)};
    }

    return {std::min(left.velocity - a_l, right.velocity - a_r),
            std::max(left.velocity + a_l, right.velocity + a_r)};
}

// CHECK: RIEMANN_HLL
Flux RiemannSolver::hll_flux(PrimitiveState left, PrimitiveState right) {
    const auto [s_l, s_r] = wave_speeds(left, right);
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

// CHECK: RIEMANN_HLLC
Flux RiemannSolver::hllc_flux(PrimitiveState left, PrimitiveState right) {
    const auto [s_l, s_r] = wave_speeds(left, right);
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
