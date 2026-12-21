#pragma once

#include "reconstruction/stencils.hpp"

#include <array>

namespace reconstruction {

double weno5(const std::array<double, 5>& averages, CellFace face,
             std::array<double, 3>* weights = nullptr);

} // namespace reconstruction
