#pragma once

#include "reconstruction/stencils.hpp"
#include "solvers/godunov.hpp"

#include <array>

class Rk3Solver : public GodunovSolver {
public:
    using FaceReconstruction = double (*)(const std::array<double, 5>& averages,
                                          reconstruction::CellFace face);

    explicit Rk3Solver(Config input, FaceReconstruction reconstruct);

protected:
    void update_grid(double dt) override;
    void compute_fluxes(double dt) override;

private:
    FaceReconstruction reconstruct_face;
};
