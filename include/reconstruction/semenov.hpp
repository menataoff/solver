#pragma once
#include "state/state.hpp"

#include <cstddef>
#include <vector>

namespace reconstruction {

enum class SemenovStart { Zero, Minmod, VanLeer };

struct SemenovPasses {
    std::size_t total = 0;
    std::size_t maximum = 0;

    void record(std::size_t passes);
};

std::vector<double> semenov_sequential_increments(
    const std::vector<double>& averages,
    bool periodic = false,
    SemenovStart start = SemenovStart::Minmod,
    SemenovPasses* statistics = nullptr);

std::vector<PrimitiveState> semenov_sequential_increments(
    const std::vector<PrimitiveState>& centers,
    bool periodic = false,
    SemenovStart start = SemenovStart::Minmod,
    SemenovPasses* statistics = nullptr);

std::vector<double> semenov_simultaneous_increments(
    const std::vector<double>& averages,
    bool periodic = false,
    SemenovStart start = SemenovStart::Minmod,
    SemenovPasses* statistics = nullptr);

std::vector<PrimitiveState> semenov_simultaneous_increments(
    const std::vector<PrimitiveState>& centers,
    bool periodic = false,
    SemenovStart start = SemenovStart::Minmod,
    SemenovPasses* statistics = nullptr);
} // namespace reconstruction
