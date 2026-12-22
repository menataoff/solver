#pragma once

#include "data_manager/data_manager.hpp"
#include "reconstruction/minmod.hpp"
#include "reconstruction/semenov.hpp"
#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <iomanip>

// в §15б.11 сравниваются наклоны на начальном слое, шагов по времени нет
inline void recon_sin(const std::string& path) {
    const auto config = YAML::LoadFile(path);
    const int n = config["grid"]["cells"].as<int>();
    if (n < 4 || n % 4) throw std::invalid_argument("Нужно N, кратное четырём");
    const double h = 2 * std::acos(-1.0) / n;
    std::vector<double> q(n + 2), mm(n), centered(n);
    for (int i = 1; i <= n; ++i)
        q[i] = std::sin((i - 0.5) * h) * std::sin(h / 2) / (h / 2);
    q[0] = q[n];
    q[n + 1] = q[1];
    for (int i = 1; i <= n; ++i) {
        mm[i - 1] = reconstruction::minmod(q[i] - q[i - 1], q[i + 1] - q[i]);
        centered[i - 1] = (q[i + 1] - q[i - 1]) / 2;
    }

    auto write = [&](std::ostream& out) {
        out << std::setprecision(16) << "scheme,N,Linf,passes\n";
        reconstruction::SemenovPasses passes;
        auto measure = [&](const char* name, const std::vector<double>& slope) {
            double error = 0;
            for (int i = 0; i < n; ++i) {
                // пропускаем обе ячейки, граничащие с максимумом или минимумом
                if (i % (n / 2) == n / 4 || (i + 1) % (n / 2) == n / 4) continue;
                for (int j = 0; j <= 100; ++j) {
                    const double x = j / 100.0;
                    double p = q[i + 1] + (x - 0.5) * slope[i];
                    error = std::max(error, std::abs(p - std::sin((i + x) * h)));
                }
            }
            out << name << ',' << n << ',' << error << ',' << passes.total << '\n';
            passes = {};
        };
        using reconstruction::SemenovStart;
        measure("lin_godunov", std::vector<double>(n));
        measure("lin_minmod", mm);
        measure("semenov_s0", reconstruction::semenov_sequential_increments(q, true, SemenovStart::Zero, &passes));
        measure("semenov_mm", reconstruction::semenov_sequential_increments(q, true, SemenovStart::Minmod, &passes));
        measure("semenov_sim", reconstruction::semenov_simultaneous_increments(q, true, SemenovStart::Minmod, &passes));
        measure("centered", centered);
    };
    DataManager().save_csv(config["output"]["file"].as<std::string>(), true, write);
}
