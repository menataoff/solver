#include "schemes/linear_schemes.hpp"
#include "reconstruction/minmod.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

bool needs_second_layer(const std::string& scheme) {
    return scheme == "beam_warming" || scheme == "tvd_minmod" || scheme == "tvd_vanleer"
        || scheme == "tvd_superbee" || scheme == "tvd_mc";
}

bool is_linear_scheme(const std::string& scheme) {
    return scheme == "upwind" || scheme == "lax_friedrichs" || scheme == "lax_wendroff"
        || needs_second_layer(scheme);
}

static double limiter(double r, const std::string& scheme) {
    if (scheme == "tvd_minmod") return reconstruction::minmod(r, 1);
    if (scheme == "tvd_vanleer") return (r + std::abs(r)) / (1 + std::abs(r));
    if (scheme == "tvd_superbee") return std::max({0.0, std::min(2*r, 1.0), std::min(r, 2.0)});
    if (scheme == "tvd_mc") return std::max(0.0, std::min({2*r, 0.5*(1+r), 2.0}));
    throw std::invalid_argument("Неизвестная схема переноса");
}

// Поток уже умножен на dt/dx. Шаблон ориентирован вдоль скорости, c >= 0.
double linear_flux(double far, double up, double down, double c, const std::string& scheme) {
    if (scheme == "upwind") return c * up;
    if (scheme == "lax_friedrichs") return 0.5 * (c * (up + down) - (down - up));

    double slope = down - up;
    if (scheme == "beam_warming") slope = up - far;
    else if (scheme != "lax_wendroff" && slope != 0)
        slope *= limiter((up - far) / slope, scheme);

    return c * (up + 0.5 * (1 - c) * slope);
}
