#pragma once

#include "data_manager/data_manager.hpp"
#include "diagnostics/diagnostics.hpp"


class Solver {
public:
    explicit Solver(Config config);
    virtual ~Solver() = default;
    void solve();

protected:
    // Схема отклоняет пробный шаг, сохраняя исходную сетку.
    struct RetryStep {}; //по сути заглушка и применяется везде, где ошибка. потом надо доделать
    virtual double stable_dt() const = 0;
    virtual void update_grid(double dt) = 0;
    double current_time() const;

    Config config;
    reconstruction::SemenovPasses semenov_passes;

private:
    virtual void apply_boundary() = 0;
    virtual double face(std::size_t index) const = 0;
    virtual PrimitiveState cell_solution(std::size_t index) const = 0;
    virtual void save_reconstruction(DataManager&) {}
    std::vector<SolutionPoint> get_solution() const;
    void save_results();
    void advance(double dt);

    DataManager data_manager;
    Statistics stats;
    double time = 0.0;
};