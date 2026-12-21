#pragma once

#include "reconstruction/stencils.hpp"

#include <array>

namespace reconstruction {

// Средние значения идут от ячейки i-2 до ячейки i+2.
double eno3(const std::array<double, 5>& averages, CellFace face,
            std::array<double, 3>* weights = nullptr);

} // namespace reconstruction
