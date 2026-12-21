#pragma once

#include "boundary/boundary.hpp"
#include "state/state.hpp"

#include <cstddef>
#include <string>

struct DomainConfig {
    double x_min;
    double x_max;
    double discontinuity;
};

struct InitialConfig {
    PrimitiveState left;
    PrimitiveState right;
    std::string profile;  // добавляем возможность задания профиля 
};

struct BoundarySideConfig {
    BoundaryType type = BoundaryType::Open;
    PrimitiveState state{};
    double alpha = 0;
    double beta = 0;
};

struct BoundaryConfig {
    BoundarySideConfig left;
    BoundarySideConfig right;
};

struct GridConfig {
    std::size_t cells = 0;
    std::size_t ghost_layers = 2;
    double cfl = 0.9;
};

struct OutputConfig {
    bool console_output;
    std::string mode = "point";
    std::string file;
    bool overwrite = false;
    double sample_x = 0;
    double sample_time;
    std::size_t points = 1001; // Число точек вывода не зависит от числа ячеек.
};

enum class CrossEnergy { Internal, Total, Weighted };

enum class WaveEstimate { Davis, Einfeldt, Toro };

struct SolverConfig {
    std::string riemann_solver; // Локальная задача Римана
    std::string solver;         // Схема на сетке
    std::size_t max_iterations_pressure = 16;
    double epsilon_pressure = 1e-6;
    //задание метода реконструкции
    std::string reconstruction = "minmod";
    double speed = 0;

    CrossEnergy energy = CrossEnergy::Internal;
    double nu1 = 0.2;
    double nu2 = 1.5;

    WaveEstimate wave_speeds = WaveEstimate::Davis;

    bool cross() const {
        return solver == "cross" || solver == "cross_q0" || solver == "cross_q1"
            || solver == "cross_q2" || solver == "cross_q12";
    }
    bool linear() const { return riemann_solver == "linear"; }
};

struct Config {
    EnvironmentProperties gas;
    DomainConfig domain;
    InitialConfig initial;
    GridConfig grid;
    BoundaryConfig boundary;
    OutputConfig output;
    SolverConfig solver;
};
