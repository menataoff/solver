#include "solvers/maccormack_2d.hpp"
#include "solvers/linear.hpp"
#include "solvers/cross.hpp"
#include "data_manager/data_manager.hpp"
#include "reconstruction/eno.hpp"
#include "reconstruction/weno.hpp"
#include "riemann_solver/riemann_solver.hpp"
#include "solvers/godunov.hpp"
#include "solvers/kolgan.hpp"
#include "solvers/gkr.hpp"
#include "solvers/rk3.hpp"

#include <exception>
#include <utility>

std::vector<SolutionPoint> sample_solution(RiemannSolver& solver, const RiemannSolution& solution,
                                           const Config& config) {
    const auto& domain = config.domain;
    const auto& output = config.output;

    auto sample_at = [&](double x) {
        double S = (x - domain.discontinuity) / output.sample_time;
        return SolutionPoint{x, solver.sample(solution, S)};
    };

    if (output.mode == "point") return {sample_at(output.sample_x)};

    std::vector<SolutionPoint> data;
    data.reserve(output.points);
    double dx = (domain.x_max - domain.x_min) / (output.points - 1);
    for (std::size_t i = 0; i < output.points - 1; ++i) {
        data.push_back(sample_at(domain.x_min + i * dx));
    }
    data.push_back(sample_at(domain.x_max));
    return data;
}

void run_exact(DataManager& manager, const Config& config) {
    RiemannSolver solver(config.solver);
    const auto solution = solver.solve(config.initial.left, config.initial.right);
    auto data = sample_solution(solver, solution, config);
    manager.write_output(config.output, data);
}

int main(int argc, char* argv[]) {
    DataManager manager;
    try {
        Config config = manager.read_config(argc > 1 ? argv[1] : "config.yaml");
        env = config.gas;

        const auto& scheme = config.solver.solver;
        if (config.solver.linear()) LinearSolver(std::move(config)).solve();
        else if (config.solver.cross()) CrossSolver(std::move(config)).solve();
        else if (scheme == "godunov") GodunovSolver(std::move(config)).solve();
        else if (scheme == "kolgan") KolganSolver(std::move(config)).solve();
        else if (scheme == "gkr") GkrSolver(std::move(config)).solve();
        else if (scheme == "rk3") {
            const auto reconstruct = config.solver.reconstruction == "weno5"
                ? reconstruction::weno5
                : reconstruction::eno3;
            Rk3Solver(std::move(config), reconstruct).solve();
        } else if (scheme == "maccormack_2d") {
            MacCormackSolver2D(std::move(config)).solve();
        } else run_exact(manager, config);
    } catch (const std::exception& error) {
        manager.log(error.what());
        return 1;
    }
}
