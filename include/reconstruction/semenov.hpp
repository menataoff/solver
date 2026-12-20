#pragma once

#include <vector>

namespace reconstruction {

std::vector<double> semenov_sequential_increments(
    const std::vector<double>& averages,
    bool periodic = false);

} // namespace reconstruction