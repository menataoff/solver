#include "mpz_solver/mpz_solver.hpp"
#include "recon_sin.hpp"
#include <iostream>

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const std::string path = argv[1];
    try {
        if (path.find("recon_sin") != std::string::npos) recon_sin(path);
        else MPZSolver().solve(path);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
