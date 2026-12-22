#pragma once

#include "solvers/solver_2d.hpp"

class MacCormackSolver2D : public Solver2D {
public:
    explicit MacCormackSolver2D(Config config);

protected:
    double stable_dt() const override;
    void update_grid(double dt) override;
    bool is_steady(double dt) const override;

private:
    ConservativeState2D update_node(const Grid2D& layer, std::size_t i, std::size_t j,
                                    double dt, bool forward) const;
    void rk3_stage(const Grid2D& layer, Grid2D& result, double dt, double weight) const;
    void predictor(double dt);
    void corrector(double dt);

    // на стенках задаём скорость, а плотность считаем из уравнения неразрывности
    void apply_boundary(const Grid2D& layer, Grid2D& result, double dt, double weight) const;

    PrimitiveState2D node_solution(std::size_t i, std::size_t j) const override;
    double c; // скорость звука при постоянной температуре
    Grid2D predicted;
};
