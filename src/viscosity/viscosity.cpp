#include "viscosity/viscosity.hpp"

// CHECK: ART_VISC 
double artificial_viscosity(double density, double sound_speed, double du, double nu1, double nu2) {
    if (du >= 0) return 0;
    return density * (nu2 * du * du - nu1 * sound_speed * du);
} //как artifivial intelligence (так называемый AI) ток artificial viscosity
