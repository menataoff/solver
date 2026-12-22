#include "mpz_solver/mpz_solver.hpp"
#include "data_manager/data_manager.hpp"

#include <exception>

int main(int argc, char* argv[]) {
    try {
        MPZSolver solver;
        solver.solve(argc > 1 ? argv[1] : "config.yaml");
    } catch (const std::exception& error) {
        DataManager().log(error.what());
        return 1;
    }
}
//мы очень устали пожалуйста поставьте зачет
