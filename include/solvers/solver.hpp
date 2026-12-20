#pragma once

#include "data_manager/data_manager.hpp"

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

private:
    virtual void apply_boundary() = 0;
    virtual double face(std::size_t index) const = 0;
    virtual PrimitiveState cell_solution(std::size_t index) const = 0;
    std::vector<SolutionPoint> get_solution() const;
    void save_results();

    DataManager data_manager;
    double time = 0.0;
};
