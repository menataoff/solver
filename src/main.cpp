#include "data_manager/data_manager.hpp"
#include "riemann_solver/riemann_solver.hpp"
#include "solvers/godunov.hpp"
#include "solvers/kolgan.hpp"
#include "solvers/gkr.hpp"

#include <exception>
#include <utility>

//TODO: переделать нах main и работу конфига (скорее доработать), сейчас слишком сложно. ССделать это потом в будущем
 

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

int main(int argc, char* argv[]) {
    DataManager manager;
    try {
        Config config = manager.read_config(argc > 1 ? argv[1] : "config.yaml");
        env = config.gas;

        if (config.solver.solver == "godunov") {
            GodunovSolver solver(std::move(config));
            solver.solve();
            return 0;
        }

        if (config.solver.solver == "kolgan") {
            KolganSolver solver(std::move(config));
            solver.solve();
            return 0;
        }

        if (config.solver.solver == "gkr") {
            GkrSolver solver(std::move(config));
            solver.solve();
            return 0;
        }

        RiemannSolver solver;
        RiemannSolution solution = solver.solve(config.initial.left, config.initial.right,
                                                 config.solver.max_iterations_pressure,
                                                 config.solver.epsilon_pressure);
        auto data = sample_solution(solver, solution, config);
        manager.write_output(config.output, data);
    } catch (const std::exception& error) {
        manager.log(error.what());
        return 1;
    }
}
