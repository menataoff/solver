#pragma once

#include <cstddef>
#include <vector>

struct Statistics {
    std::size_t steps = 0;
    double cpu_s = 0.0;

    double recon_s = 0;
    double char_s = 0;
    double flux_s = 0;
    bool negative_predictor = false;

    double previous_tv = 0.0;
    double tv_growth = 0.0;
};

double total_variation(const std::vector<double>& q, bool periodic);

void update_tv(Statistics& stats, double tv);