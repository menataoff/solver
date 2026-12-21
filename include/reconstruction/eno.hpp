#pragma once

#include <array>

namespace reconstruction {

enum class CellFace { Left, Right };

// Средние значения идут от ячейки i-2 до ячейки i+2.
double eno3(const std::array<double, 5>& averages, CellFace face);

} // namespace reconstruction
