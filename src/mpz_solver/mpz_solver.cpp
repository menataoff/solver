#include "solvers/maccormack.hpp"
#include "mpz_solver/mpz_solver.hpp"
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

#include <vector>
#include <utility>

static std::vector<SolutionPoint> sample_solution(RiemannSolver& solver, const RiemannSolution& solution,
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

static void run_exact(DataManager& manager, const Config& config) {
    RiemannSolver solver(config.solver);
    const auto solution = solver.solve(config.initial.left, config.initial.right);
    auto data = sample_solution(solver, solution, config);
    manager.write_output(config.output, data);
}

void MPZSolver::solve(const std::string& config_path) {
    DataManager manager;
    Config config = manager.read_config(config_path);
    env = config.gas;

    const auto& scheme = config.solver.solver;
    if (scheme == "maccormack") MacCormackSolver(std::move(config)).solve();
    else if (config.problem.linear()) LinearSolver(std::move(config)).solve();
    else if (config.solver.cross()) CrossSolver(std::move(config)).solve();
    else if (scheme == "godunov") GodunovSolver(std::move(config)).solve();
    else if (scheme == "kolgan") KolganSolver(std::move(config)).solve();
    else if (scheme == "gkr") GkrSolver(std::move(config)).solve();
    else if (scheme == "rk3") {
        const auto reconstruct = config.solver.reconstruction == "weno5"
            ? reconstruction::weno5
            : reconstruction::eno3;
        Rk3Solver(std::move(config), reconstruct).solve();
    } else if (config.problem.model == "cavity") {
        MacCormackSolver2D(std::move(config)).solve();
    } else run_exact(manager, config);
}
