#pragma once

#include "boundary/boundary.hpp"
#include "reconstruction/semenov.hpp"
#include "state/state.hpp"

#include <cstddef>
#include <string>

struct ProblemConfig {
    std::string model = "gas";
    std::string test = "custom";

    bool linear() const { return model == "linear"; }
    bool scalar() const { return linear() || model == "hopf"; }
};

struct DomainConfig {
    double x_min;
    double x_max;
    double discontinuity;
    double length_x = 0;
    double length_y = 0;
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
    std::size_t nx = 0;
    std::size_t ny = 0;
};

struct OutputConfig {
    bool console_output;
    std::string mode = "point";
    std::string file;
    bool overwrite = false;
    double sample_x = 0;
    double sample_time;
    std::size_t points = 1001; // Число точек вывода не зависит от числа ячеек.
    std::size_t save_every = 1;
    std::string reconstruction_file;
    std::string tables;
    int run_id = 0;
    bool timing = false;
};

enum class CrossEnergy { Internal, Total, Weighted };
enum class ReconstructionVariables { Characteristic, Conservative };
enum class TimeStepMode { Cfl, WenoSmooth };

enum class WaveEstimate { Davis, Einfeldt, Toro };

struct SolverConfig {
    std::string riemann_solver; // Локальная задача Римана
    std::string solver;         // Схема на сетке
    std::size_t max_iterations_pressure = 16;
    double epsilon_pressure = 1e-6;
    //задание метода реконструкции
    std::string reconstruction = "minmod";
    ReconstructionVariables reconstruction_variables = ReconstructionVariables::Characteristic;
    reconstruction::SemenovStart semenov_start = reconstruction::SemenovStart::Minmod;
    double speed = 0;
    double kappa = 1.0;
    bool alternate = false;
    bool use_rk3 = false;

    CrossEnergy energy = CrossEnergy::Internal;
    double nu1 = 0.2;
    double nu2 = 1.5;

    WaveEstimate wave_speeds = WaveEstimate::Davis;
    TimeStepMode time_step = TimeStepMode::Cfl;

    bool cross() const { return solver == "cross"; }
    bool semenov() const {
        return reconstruction == "semenov_sequential" || reconstruction == "semenov_simultaneous";
    }
};

struct CavityConfig {
    double density;
    double lid_velocity;
    double reynolds;
    double mach;
    double tolerance = 1e-5;
};

struct Config {
    EnvironmentProperties gas;
    DomainConfig domain{};
    InitialConfig initial{};
    GridConfig grid;
    BoundaryConfig boundary;
    OutputConfig output;
    SolverConfig solver;
    CavityConfig cavity{};
    ProblemConfig problem;
};
