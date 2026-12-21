#include "diagnostics/diagnostics.hpp"

#include <cmath>

double total_variation(const std::vector<double>& q, bool periodic) {

    double tv = 0.0;

    for (std::size_t i = 1; i < q.size(); ++i)
        tv += std::abs(q[i] - q[i - 1]);

    if (periodic)
        tv += std::abs(q.front() - q.back());

    return tv;
}

void update_tv(Statistics& stats, double tv) {

    if (stats.steps > 0) {

        double growth = tv - stats.previous_tv;

        if (stats.steps == 1 || growth > stats.tv_growth)
            stats.tv_growth = growth;
    }

    stats.previous_tv = tv;
}