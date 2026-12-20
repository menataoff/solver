#pragma once

#include "state/state.hpp"

namespace reconstruction {

PrimitiveState kolgan_increment(
    const PrimitiveState& left,
    const PrimitiveState& center,
    const PrimitiveState& right);

// Состояния у левого и правого краёв изнутри одной ячейки.
struct CellFaceStates {
    PrimitiveState left;
    PrimitiveState right;
};
//функция вычесления значениях на гранях ячейк 
CellFaceStates kolgan_face_states(
    const PrimitiveState& center,
    const PrimitiveState& increment);

} // namespace reconstruction