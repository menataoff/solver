#include "reconstruction/minmod.hpp"
#include <cmath>

namespace reconstruction{

    double minmod(double a, double b) {
    if ((a > 0.0 && b > 0.0) || (a < 0.0 && b < 0.0)) {
        return std::abs(a) <= std::abs(b) ? a : b;
    }

    return 0.0;
}

}