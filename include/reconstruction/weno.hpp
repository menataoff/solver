#pragma once

#include "reconstruction/stencils.hpp"

#include <array>

namespace reconstruction {

double weno5(const std::array<double, 5>& averages, CellFace face);

} // namespace reconstruction
