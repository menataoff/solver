#pragma once

#include "solvers/lagrange.hpp"

class CrossSolver : public LagrangeSolver {
public:
    explicit CrossSolver(Config config);

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;

private:
    double nu1;
    double nu2;

    void compute_viscosity(LagrangeGrid& layer) const;
    void update_velocity(LagrangeGrid& next, const std::vector<double>& pressure, double dt) const;
    void move_nodes(LagrangeGrid& next, double dt) const;
    void update_energy(LagrangeGrid& next, const std::vector<double>& pressure, double dt) const;
    double node_pressure(const std::vector<double>& pressure, std::size_t i) const;
};
