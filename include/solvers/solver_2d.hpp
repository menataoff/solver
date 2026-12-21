#pragma once

#include "data_manager/data_manager.hpp"
#include "grid/grid_2d.hpp"

class Solver2D {
public:
    explicit Solver2D(Config config);
    virtual ~Solver2D() = default;

    void solve();
    double current_time() const;
    const Grid2D& get_solution() const;

protected:
    struct RetryStep {};

    virtual double stable_dt() const = 0;
    virtual void update_grid(double dt) = 0;
    virtual bool is_steady(double) const { return false; }
    //позволяет конкретному решателю дополнительно определить критерий установления течения

    Config config;
    Grid2D grid;
    Grid2D next;
    std::size_t step = 0;

private:
    void initialize_grid();
    virtual PrimitiveState2D node_solution(std::size_t i, std::size_t j) const = 0;
    void save_results();
    DataManager data_manager;
    bool advance(double dt);
    double time = 0.0;
};
