#include "schemes/linear_schemes.hpp"

#include <algorithm>
#include <cmath>

static double upwind(double u_l, double u, double c) {

    return u - c * (u - u_l);
}

static double lax_friedrichs(double u_l, double u_r, double c) {

    return 0.5 * (u_l + u_r) - 0.5 * c * (u_r - u_l);
}

static double lax_wendroff(double u_l, double u, double u_r, double c) {

    return u - 0.5 * c * (u_r - u_l)
             + 0.5 * c * c * (u_r - 2.0 * u + u_l);
}

static double beam_warming(double u_ll, double u_l, double u, double c) {

    return u - 0.5 * c * (3.0 * u - 4.0 * u_l + u_ll)
             + 0.5 * c * c * (u - 2.0 * u_l + u_ll);
}

double limiter(double r, const std::string& scheme) {

    if (scheme == "tvd_minmod")
        return std::max(0.0, std::min(1.0, r));

    if (scheme == "tvd_vanleer")
        return (r + std::abs(r)) / (1.0 + std::abs(r));

    if (scheme == "tvd_superbee")
        return std::max({0.0, std::min(2.0 * r, 1.0),
                              std::min(r, 2.0)});

    if (scheme == "tvd_mc")
        return std::max(0.0, std::min({2.0 * r, 0.5 * (1.0 + r), 2.0}));

    return 0.0;
}

static double tvd_flux(double u_l, double u, double u_r,
                       double c, const std::string& scheme) {

    double du_l = u - u_l;
    double du_r = u_r - u;

    if (du_r == 0.0)
        return u;

    double r = du_l / du_r;

    double phi = limiter(r, scheme);

    return u + 0.5 * (1.0 - c) * phi * du_r;
}

void linear_step(const std::vector<double>& u,
                 std::vector<double>& next,
                 double c,
                 const std::string& scheme) {

    int n = static_cast<int>(u.size());

    for (int i = 0; i < n; ++i) {

        double u_ll = u[(i - 2 + n) % n];
        double u_l = u[(i - 1 + n) % n];
        double u_r = u[(i + 1) % n];

        if (scheme == "upwind")
            next[i] = upwind(u_l, u[i], c);

        else if (scheme == "lax_friedrichs")
            next[i] = lax_friedrichs(u_l, u_r, c);

        else if (scheme == "lax_wendroff")
            next[i] = lax_wendroff(u_l, u[i], u_r, c);

        else if (scheme == "beam_warming")
            next[i] = beam_warming(u_ll, u_l, u[i], c);

        else {

            double f_l = tvd_flux(u_ll, u_l, u[i], c, scheme);
            double f_r = tvd_flux(u_l, u[i], u_r, c, scheme);

            next[i] = u[i] - c * (f_r - f_l);
        }
    }
}