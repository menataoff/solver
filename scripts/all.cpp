#include "mpz_solver/mpz_solver.hpp"

#include "recon_sin.hpp"
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>

namespace fs = std::filesystem;

int main(int argc, char** argv) {
    std::vector<std::string> configs;
    for (const auto& entry : fs::recursive_directory_iterator("configs")) {
        const auto path = entry.path().string();
        if (!entry.is_regular_file() || entry.path().extension() != ".yaml") continue;
        if (argc > 1 && path.find(argv[1]) == std::string::npos) continue;
        configs.push_back(path);
    }
    if (configs.empty()) {
        std::cerr << "Конфиги не найдены\n";
        return 1;
    }

    std::sort(configs.begin(), configs.end());
    MPZSolver solver;
    int errors = 0;
    for (const auto& path : configs) {
        std::cout << path << std::endl;
        auto folder = fs::path(path).parent_path().filename();
        auto result = "results" / folder / fs::path(path).stem();
        fs::create_directories(result.parent_path());
        auto failure = result.string() + ".error.txt";
        try {
            if (folder == "recon_sin_semenov") recon_sin(path);
            else solver.solve(path);
            fs::remove(failure);
        } catch (const std::exception& error) {
            std::cerr << path << " — " << error.what() << '\n';
            std::ofstream(failure) << error.what() << '\n';
            ++errors;
        }
    }
    std::cout << "Расчётов " << configs.size() << ", ошибок " << errors << '\n';
    return errors ? 1 : 0;
}
