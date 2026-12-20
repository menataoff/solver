#pragma once

#include "data_manager/data_manager.hpp"
#include "grid/grid.hpp"

class Solver {
public:
    explicit Solver(Config config);
    virtual ~Solver() = default;
    void solve();

protected:
    virtual double stable_dt() const = 0;
    virtual void update_grid(double dt) = 0;
    double current_time() const;

    Config config;
    Grid grid;

private:
    ConservativeState cell_state(PrimitiveState state) const;
    void fill_ghost_cells(double time);
    void save_results(double time);

    DataManager data_manager;
    double time = 0.0;
};
