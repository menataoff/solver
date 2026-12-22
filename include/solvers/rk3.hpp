#pragma once

#include "reconstruction/stencils.hpp"
#include "solvers/godunov.hpp"

#include <array>
#include <iosfwd>

class Rk3Solver : public GodunovSolver {
public:
    using FaceReconstruction = double (*)(const std::array<double, 5>& averages,
                                          reconstruction::CellFace face,
                                          std::array<double, 3>* weights);

    explicit Rk3Solver(Config input, FaceReconstruction reconstruct);

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;
    void compute_fluxes(double dt) override;

private:
    void reconstruct_faces(std::ostream* diagnostics);
    void save_reconstruction(DataManager& data_manager) override;

    FaceReconstruction reconstruct_face;
};
