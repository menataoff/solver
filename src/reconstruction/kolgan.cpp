#include "reconstruction/kolgan.hpp"
#include "reconstruction/minmod.hpp"

namespace reconstruction {

PrimitiveState kolgan_increment(
    const PrimitiveState& left,
    const PrimitiveState& center,
    const PrimitiveState& right) {
    return {
        minmod(center.density - left.density, right.density - center.density),
        minmod(center.velocity - left.velocity, right.velocity - center.velocity),
        minmod(center.pressure - left.pressure, right.pressure - center.pressure),
    };
}

//вычесление значений на краях ячейки
CellFaceStates kolgan_face_states(
    const PrimitiveState& center,
    const PrimitiveState& increment) {
    const PrimitiveState left{
        center.density - 0.5 * increment.density,
        center.velocity - 0.5 * increment.velocity,
        center.pressure - 0.5 * increment.pressure
    };

    const PrimitiveState right{
        center.density + 0.5 * increment.density,
        center.velocity + 0.5 * increment.velocity,
        center.pressure + 0.5 * increment.pressure
    };

    return {left, right};
}

} // namespace reconstruction