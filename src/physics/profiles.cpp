#include "physics/profiles.hpp"

#include <cmath>

static const double pi = std::acos(-1.0);

PrimitiveState smooth_wave_average(double x_l, double x_r) {
    const double width = x_r - x_l;
    const double center = x_l + 0.5 * width;
    const double half_phase_width = pi * width;
    // Точное среднее синуса по ячейке.
    const double density = 1.0 + 0.2 * std::sin(2.0 * pi * center)
        * (std::sin(half_phase_width) / half_phase_width);
    return {density, 1.0, 1.0};
}

double linear_profile(double x, const std::string& profile) {

    if (profile == "hopf")
        return 0.5 + 0.25 * std::sin(2.0 * pi * x);

    if (profile == "lin_sine")
        return std::sin(2.0 * pi * x);

    if (profile == "combined") {

        if (x > 0.1 && x < 0.3)
            return 1.0;

        if (x > 0.45 && x < 0.95) {
            double s = std::sin(pi * (x - 0.45) / 0.5);

            return s * s;
        }
    }

    return 0.0;
}

double linear_average(double x_l, double x_r, double time,
                      double speed, const std::string& profile) {

    const int n = 5;

    double dx = (x_r - x_l) / n;

    double sum = 0.0;

    for (int i = 0; i < n; ++i) {

        double x = x_l + (i + 0.5) * dx;

        x -= speed * time;

        x -= std::floor(x); //периодичность , флор округляет до ближайшего целого вниз, если вхыодлим за границу берем ближайушнею в области

        sum += linear_profile(x, profile);
    }

    return sum / n;
}
