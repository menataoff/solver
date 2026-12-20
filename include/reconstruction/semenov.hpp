#pragma once
#include "state/state.hpp"

#include <vector>

namespace reconstruction {

std::vector<double> semenov_sequential_increments(
    const std::vector<double>& averages,
    bool periodic = false);

std::vector<PrimitiveState> semenov_sequential_increments(
    const std::vector<PrimitiveState>& centers,
    bool periodic = false);

std::vector<double> semenov_simultaneous_increments(
    const std::vector<double>& averages,
    bool periodic = false);

std::vector<PrimitiveState> semenov_simultaneous_increments(
    const std::vector<PrimitiveState>& centers,
    bool periodic = false);
} // namespace reconstruction
