#include "data_manager/data_manager.hpp"

#include "schemes/linear_schemes.hpp"
#include <yaml-cpp/yaml.h>
#include <stdexcept>
#include <cmath>

namespace {

void copy_settings(YAML::Node target, const YAML::Node& source) {
    if (!source) return;

    for (const auto& item : source)
        target[item.first.as<std::string>()] = item.second;
}

YAML::Node expand_config(const YAML::Node& root) {
    const auto test = root["problem"]["test"].as<std::string>();
    const auto scheme = root["method"]["scheme"].as<std::string>();
    const auto solver = root["method"]["solver"].as<std::string>();

    const auto task = root["tasks"][test];
    const auto scheme_settings = root["schemes"][scheme];
    const auto solver_settings = root["solvers"][solver];

    if (!task)
        throw std::runtime_error("Неизвестная задача: " + test);

    if (!scheme_settings)
        throw std::runtime_error("Неизвестная схема: " + scheme);

    if (!solver_settings)
        throw std::runtime_error("Неизвестный решатель: " + solver);

    YAML::Node config = YAML::Clone(task);

    config["problem"]["model"] = task["model"];
    config["problem"]["test"] = test;

    config["method"] = YAML::Node(YAML::NodeType::Map);

    copy_settings(config["method"], scheme_settings);
    copy_settings(config["method"], solver_settings);
    copy_settings(config["method"], root["method"]);
    copy_settings(config["grid"], root["grid"]);
    copy_settings(config["output"], root["output"]);

    return config;
}

ProblemConfig read_problem(YAML::Node root) {
    ProblemConfig problem;

    YAML::Node method = root["method"];

    const auto scheme = method["scheme"].as<std::string>();
    const auto solver = method["solver"].as<std::string>("");

    // для старых конфигов определяем модель по методу
    if (scheme == "maccormack_2d")
        problem.model = "cavity";
    else if (solver == "linear" || solver == "hopf")
        problem.model = solver;

    if (root["problem"]) {
        problem.model =
            root["problem"]["model"].as<std::string>(problem.model);

        problem.test =
            root["problem"]["test"].as<std::string>("custom");
    }

    // старые YAML без problem читаются по прежним правилам
    if (!root["problem"])
        return problem;

    // переводим новый формат в существующие настройки решателя
    if (!method["solver"]) {
        if (problem.model == "linear" || problem.model == "hopf")
            method["solver"] = problem.model;

        else if (scheme == "cross"
              || scheme == "maccormack"
              || scheme == "maccormack_2d")
            method["solver"] = "none";

        else if (scheme == "none")
            method["solver"] = "exact";

        else
            throw std::runtime_error("Не задан method.solver");
    }

    const auto flux = method["solver"].as<std::string>();

    if (problem.model == "linear") {

        if (flux != "linear"
            || (!is_linear_scheme(scheme) && scheme != "maccormack"))
            throw std::runtime_error("Несовместимый метод для linear");

    } else if (problem.model == "hopf") {

        if (flux != "hopf" || scheme != "maccormack")
            throw std::runtime_error("Несовместимый метод для hopf");

    } else if (problem.model == "cavity") {

        if (flux != "none" || scheme != "maccormack_2d")
            throw std::runtime_error("Несовместимый метод для cavity");

    } else if (problem.model == "gas") {

        if (flux == "linear"
            || flux == "hopf"
            || scheme == "maccormack_2d")
            throw std::runtime_error("Несовместимый метод для gas");

    } else {

        throw std::runtime_error(
            "Неизвестный problem.model: " + problem.model
        );
    }

    return problem;
}

void apply_test(YAML::Node root, const ProblemConfig& problem) {
    if (problem.test == "custom")
        return;

    if (problem.test != "sod" || problem.model != "gas")
        throw std::runtime_error(
            "Неизвестный или несовместимый problem.test: "
            + problem.test
        );

    if (!root["gas"]["gamma"])
        root["gas"]["gamma"] = 1.4;

    if (!root["domain"]["x_min"])
        root["domain"]["x_min"] = 0.0;

    if (!root["domain"]["x_max"])
        root["domain"]["x_max"] = 1.0;

    if (!root["domain"]["discontinuity"])
        root["domain"]["discontinuity"] = 0.5;

    if (!root["grid"]["cells"])
        root["grid"]["cells"] = 200;

    if (!root["grid"]["ghost_layers"])
        root["grid"]["ghost_layers"] = 2;

    if (!root["grid"]["cfl"])
        root["grid"]["cfl"] = 0.4;

    if (!root["initial"]["left"]["rho"])
        root["initial"]["left"]["rho"] = 1.0;

    if (!root["initial"]["left"]["u"])
        root["initial"]["left"]["u"] = 0.0;

    if (!root["initial"]["left"]["p"])
        root["initial"]["left"]["p"] = 1.0;

    if (!root["initial"]["right"]["rho"])
        root["initial"]["right"]["rho"] = 0.125;

    if (!root["initial"]["right"]["u"])
        root["initial"]["right"]["u"] = 0.0;

    if (!root["initial"]["right"]["p"])
        root["initial"]["right"]["p"] = 0.1;

    if (!root["boundary"]["left"]["type"])
        root["boundary"]["left"]["type"] = "open";

    if (!root["boundary"]["right"]["type"])
        root["boundary"]["right"]["type"] = "open";

    if (!root["output"]["sample_time"])
        root["output"]["sample_time"] = 0.2;
}

EnvironmentProperties read_gas(const YAML::Node& gas) {
    return {gas["gamma"].as<double>()};
}

void read_cross(const YAML::Node& method, SolverConfig& config) {
    if (config.riemann_solver != "none")
        throw std::runtime_error(
            "Для схемы крест задайте method.solver: none"
        );

    const auto energy = method["energy"].as<std::string>("internal");

    if (energy == "total")
        config.energy = CrossEnergy::Total;

    else if (energy == "weighted")
        config.energy = CrossEnergy::Weighted;

    else if (energy != "internal")
        throw std::runtime_error(
            "method.energy: internal, total или weighted"
        );

    config.nu1 = method["nu1"].as<double>(config.nu1);
    config.nu2 = method["nu2"].as<double>(config.nu2);

    if (!std::isfinite(config.nu1)
        || !std::isfinite(config.nu2)
        || config.nu1 < 0
        || config.nu2 < 0)
        throw std::runtime_error(
            "Коэффициенты method.nu1 и method.nu2 "
            "должны быть неотрицательными"
        );
}

SolverConfig read_method(const YAML::Node& method) {
    SolverConfig config;

    config.riemann_solver = method["solver"].as<std::string>();
    config.solver = method["scheme"].as<std::string>();

    if (method["wave_speeds"]) {

        const auto name = method["wave_speeds"].as<std::string>();

        if (name == "einfeldt")
            config.wave_speeds = WaveEstimate::Einfeldt;

        else if (name == "toro")
            config.wave_speeds = WaveEstimate::Toro;

        else if (name != "davis")
            throw std::runtime_error(
                "Для method.wave_speeds доступны davis, einfeldt и toro"
            );
    }

    if (config.solver == "maccormack") {
        if (config.scalar())
            config.kappa = 0;

        if (method["alternate"])
            config.alternate = method["alternate"].as<bool>();

        if (method["kappa"])
            config.kappa = method["kappa"].as<double>();
    }

    if (config.cross())
        read_cross(method, config);

    if (config.linear())
        config.speed = method["speed"].as<double>();

    if (method["max_iterations_pressure"])
        config.max_iterations_pressure =
            method["max_iterations_pressure"].as<std::size_t>();

    if (method["epsilon_pressure"])
        config.epsilon_pressure =
            method["epsilon_pressure"].as<double>();

    if (method["reconstruction"])
        config.reconstruction =
            method["reconstruction"].as<std::string>();

    if (method["time_step"]) {

        const auto time_step = method["time_step"].as<std::string>();

        if (time_step == "weno_smooth") {

            if (config.solver != "rk3"
                || config.reconstruction != "weno5")
                throw std::runtime_error(
                    "Для method.time_step: weno_smooth "
                    "выберите rk3 с weno5"
                );

            config.time_step = TimeStepMode::WenoSmooth;

        } else if (time_step != "cfl") {

            throw std::runtime_error(
                "Для method.time_step задайте cfl или weno_smooth"
            );
        }
    }

    if (method["reconstruction_variables"]) {

        if (config.solver != "rk3")
            throw std::runtime_error(
                "method.reconstruction_variables доступен для rk3"
            );

        const auto variables =
            method["reconstruction_variables"].as<std::string>();

        if (variables == "conservative") {

            config.reconstruction_variables =
                ReconstructionVariables::Conservative;

        } else if (variables != "characteristic") {

            throw std::runtime_error(
                "Для method.reconstruction_variables "
                "задайте characteristic или conservative"
            );
        }
    }

    if (method["semenov_start"]) {

        if (!config.semenov())
            throw std::runtime_error(
                "method.semenov_start доступен "
                "для реконструкции Семёнова"
            );

        const auto start = method["semenov_start"].as<std::string>();

        if (start == "zero") {

            config.semenov_start =
                reconstruction::SemenovStart::Zero;

        } else if (start == "vanleer") {

            config.semenov_start =
                reconstruction::SemenovStart::VanLeer;

        } else if (start != "minmod") {

            throw std::runtime_error(
                "Для method.semenov_start задайте zero, minmod или vanleer"
            );
        }
    }

    return config;
}

DomainConfig read_domain(
    const YAML::Node& domain,
    bool has_discontinuity
) {
    DomainConfig config{};

    config.x_min = domain["x_min"].as<double>();
    config.x_max = domain["x_max"].as<double>();

    if (has_discontinuity) {
        config.discontinuity =
            domain["discontinuity"].as<double>();
    }

    return config;
}

PrimitiveState read_state(const YAML::Node& state, bool linear) {
    if (linear) {

        const double q = state["q"].as<double>();

        if (!std::isfinite(q))
            throw std::runtime_error("Проверь значение q");

        return {q, 0, 0};
    }

    return {
        state["rho"].as<double>(),
        state["u"].as<double>(),
        state["p"].as<double>()
    };
}

InitialConfig read_initial(
    const YAML::Node& initial,
    const SolverConfig& solver
) {
    InitialConfig config{};

    if (!initial["profile"]) {

        config.left =
            read_state(initial["left"], solver.scalar());

        config.right =
            read_state(initial["right"], solver.scalar());

        return config;
    }

    config.profile = initial["profile"].as<std::string>();

    if (solver.scalar()) {

        if (config.profile != "lin_sine"
            && config.profile != "combined"
            && config.profile != "hopf")
            throw std::runtime_error(
                "Для скалярной задачи задайте "
                "initial.profile lin_sine, combined или hopf"
            );

    } else if (config.profile != "smooth"
               || solver.cross()
               || solver.solver == "none") {

        throw std::runtime_error(
            "Профиль smooth доступен "
            "для эйлеровых сеточных схем газа"
        );
    }

    return config;
}

BoundaryType read_boundary_type(const std::string& type) {
    if (type == "open") return BoundaryType::Open;
    if (type == "wall") return BoundaryType::Wall;
    if (type == "fixed") return BoundaryType::Fixed;
    if (type == "periodic") return BoundaryType::Periodic;
    if (type == "mixed") return BoundaryType::Mixed;

    throw std::runtime_error("Неизвестный тип границы: " + type);
}

BoundarySideConfig read_side(
    const YAML::Node& side,
    bool linear
) {
    BoundarySideConfig config;

    config.type =
        read_boundary_type(side["type"].as<std::string>());

    if (linear && (config.type == BoundaryType::Wall
                || config.type == BoundaryType::Mixed))
        throw std::runtime_error(
            "Для переноса доступны open, fixed и periodic"
        );

    if (config.type == BoundaryType::Fixed)
        config.state = read_state(side["state"], linear);

    if (config.type == BoundaryType::Mixed) {
        config.alpha = side["alpha"].as<double>();
        config.beta = side["beta"].as<double>();
    }

    return config;
}

BoundaryConfig read_boundary(
    const YAML::Node& boundary,
    bool linear
) {
    if (!boundary)
        return {};

    return {
        read_side(boundary["left"], linear),
        read_side(boundary["right"], linear)
    };
}

GridConfig read_grid(const YAML::Node& grid) {
    GridConfig config;

    if (!grid)
        return config;

    if (!grid["cells"])
        throw std::runtime_error("Не задано grid.cells");

    config.cells = grid["cells"].as<std::size_t>();

    if (grid["ghost_layers"])
        config.ghost_layers =
            grid["ghost_layers"].as<std::size_t>();

    if (grid["cfl"])
        config.cfl = grid["cfl"].as<double>();

    if (config.cells == 0
        || config.ghost_layers == 0
        || config.ghost_layers > config.cells
        || !std::isfinite(config.cfl)
        || config.cfl <= 0)
        throw std::runtime_error(
            "Проверь grid.cells, grid.ghost_layers и grid.cfl"
        );

    return config;
}

OutputConfig read_output(const YAML::Node& output) {
    OutputConfig config;

    std::string destination =
        output["destination"].as<std::string>();

    if (destination != "console" && destination != "file")
        throw std::runtime_error(
            "output.destination: console или file"
        );

    config.console_output = destination == "console";
    config.sample_time = output["sample_time"].as<double>();

    if (output["file"])
        config.file = output["file"].as<std::string>();

    if (output["reconstruction_file"])
        config.reconstruction_file =
            output["reconstruction_file"].as<std::string>();

    if (output["overwrite"])
        config.overwrite = output["overwrite"].as<bool>();

    if (output["mode"])
        config.mode = output["mode"].as<std::string>();

    if (output["points"])
        config.points = output["points"].as<std::size_t>();

    if (output["sample_x"])
        config.sample_x = output["sample_x"].as<double>();

    else if (config.mode == "point")
        throw std::runtime_error("Не задан output.sample_x");

    return config;
}

void read_cavity(const YAML::Node& root, Config& config) {
    if (config.solver.riemann_solver != "none")
        throw std::runtime_error(
            "Для maccormack_2d задайте method.solver: none"
        );

    const auto domain = root["domain"];

    config.domain.length_x = domain["length_x"].as<double>();
    config.domain.length_y = domain["length_y"].as<double>();

    const auto grid = root["grid"];

    config.grid.nx = grid["nx"].as<std::size_t>();
    config.grid.ny = grid["ny"].as<std::size_t>();
    config.grid.cfl = grid["cfl"].as<double>();

    const auto cavity = root["cavity"];

    auto& flow = config.cavity;

    flow.density = cavity["rho"].as<double>();
    flow.lid_velocity = cavity["lid_velocity"].as<double>();
    flow.reynolds = cavity["reynolds"].as<double>();

    if (!std::isfinite(flow.reynolds) || flow.reynolds <= 0)
        throw std::runtime_error(
            "cavity.reynolds должен быть положительным"
        );

    flow.mach = cavity["mach"].as<double>();

    if (cavity["tolerance"])
        flow.tolerance = cavity["tolerance"].as<double>();

    const auto gas = root["gas"];

    if (gas && gas["g_x"])
        config.gas.g_x = gas["g_x"].as<double>();

    if (gas && gas["g_y"])
        config.gas.g_y = gas["g_y"].as<double>();

    // вязкость через число Рейнольдса
    config.gas.mu =
        flow.density
        * std::abs(flow.lid_velocity)
        * config.domain.length_x
        / flow.reynolds;
}

void check_cavity(const Config& config) {
    const auto& flow = config.cavity;

    auto positive = [](double x) {
        return std::isfinite(x) && x > 0;
    };

    if (!positive(config.domain.length_x)
        || !positive(config.domain.length_y))
        throw std::runtime_error("Проверь размеры каверны");

    if (config.grid.nx < 3
        || config.grid.ny < 3
        || !positive(config.grid.cfl)
        || config.grid.cfl > 1)
        throw std::runtime_error(
            "Для каверны нужны минимум три узла "
            "по каждой оси и CFL в (0, 1]"
        );

    if (!positive(flow.density)
        || !positive(std::abs(flow.lid_velocity))
        || !positive(flow.mach)
        || !positive(flow.tolerance)
        || !positive(config.gas.mu))
        throw std::runtime_error(
            "Проверь параметры течения в cavity"
        );

    if (!std::isfinite(config.gas.g_x)
        || !std::isfinite(config.gas.g_y))
        throw std::runtime_error("Проверь gas.g_x и gas.g_y");

    if (config.output.mode != "profile"
        || !positive(config.output.sample_time))
        throw std::runtime_error(
            "Для каверны нужны output.mode: profile "
            "и положительное sample_time"
        );

    if (!config.output.console_output && config.output.file.empty())
        throw std::runtime_error("Не задан output.file");
}

void check_config(const Config& config) {
    const auto& domain = config.domain;
    const auto& output = config.output;

    const bool has_discontinuity = config.initial.profile.empty();

    if (!std::isfinite(config.gas.gamma) || config.gas.gamma <= 1)
        throw std::runtime_error("gas.gamma должен быть больше 1");

    if (has_discontinuity
        && !config.solver.scalar()
        && (!is_valid_state(config.initial.left)
            || !is_valid_state(config.initial.right)))
        throw std::runtime_error(
            "Проверь начальные состояния газа"
        );

    if (config.solver.max_iterations_pressure == 0
        || !(config.solver.epsilon_pressure > 0))
        throw std::runtime_error(
            "Проверь параметры метода Ньютона"
        );

    if (!std::isfinite(domain.x_min)
        || !std::isfinite(domain.x_max)
        || !(domain.x_min < domain.x_max))
        throw std::runtime_error(
            "Проверь границы domain.x_min и domain.x_max"
        );

    if (has_discontinuity
        && !(domain.x_min < domain.discontinuity
             && domain.discontinuity < domain.x_max))
        throw std::runtime_error(
            "Разрыв должен находиться внутри области"
        );

    if (output.mode != "point" && output.mode != "profile")
        throw std::runtime_error(
            "output.mode: point или profile"
        );

    if (!std::isfinite(output.sample_time)
        || output.sample_time <= 0
        || (output.mode == "profile" && output.points < 2))
        throw std::runtime_error(
            "Нужно положительное время и минимум две точки профиля"
        );

    if (!output.console_output && output.file.empty())
        throw std::runtime_error("Не задан output.file");

    const auto& solver = config.solver.riemann_solver;
    const auto& scheme = config.solver.solver;

    if (scheme == "maccormack") {

        if (solver != "none" && !config.solver.scalar())
            throw std::runtime_error(
                "Для maccormack задайте method.solver: "
                "none, linear или hopf"
            );

        if (config.solver.scalar() && config.solver.kappa != 0)
            throw std::runtime_error(
                "Вязкость по давлению применяется только к газу"
            );

        if (!std::isfinite(config.solver.speed)
            || !std::isfinite(config.solver.kappa)
            || config.solver.kappa < 0)
            throw std::runtime_error(
                "Проверь method.speed и method.kappa"
            );

    } else if (config.solver.linear()) {

        if (!is_linear_scheme(scheme)
            || !std::isfinite(config.solver.speed))
            throw std::runtime_error(
                "Проверь схему переноса и method.speed"
            );

        if (needs_second_layer(scheme)
            && config.grid.ghost_layers < 2)
            throw std::runtime_error(
                "Схеме переноса нужны два слоя фиктивных ячеек"
            );

    } else if (config.solver.cross()) {

        if (config.boundary.left.type == BoundaryType::Mixed
            || config.boundary.right.type == BoundaryType::Mixed)
            throw std::runtime_error(
                "Для схемы крест не поддерживается mixed"
            );

    } else {

        if (solver != "exact"
            && solver != "hll"
            && solver != "hllc"
            && solver != "roe"
            && solver != "osher")
            throw std::runtime_error(
                "Неизвестный решатель Римана"
            );

        if (scheme != "none"
            && scheme != "godunov"
            && scheme != "kolgan"
            && scheme != "gkr"
            && scheme != "rk3")
            throw std::runtime_error(
                "Неизвестная сеточная схема"
            );

        if (scheme == "none" && solver != "exact")
            throw std::runtime_error(
                "Для none доступен только exact"
            );
    }

    const auto& reconstruction = config.solver.reconstruction;

    const bool use_semenov = config.solver.semenov();

    const bool use_rk3_reconstruction =
        reconstruction == "eno3" || reconstruction == "weno5";

    if (reconstruction != "minmod"
        && !use_semenov
        && !use_rk3_reconstruction)
        throw std::runtime_error(
            "Для method.reconstruction доступны minmod, "
            "semenov_sequential, semenov_simultaneous, eno3 и weno5"
        );

    if ((scheme == "rk3") != use_rk3_reconstruction)
        throw std::runtime_error(
            "Для rk3 нужна реконструкция eno3 или weno5. "
            "Обе доступны только для rk3"
        );

    if (config.solver.reconstruction_variables ==
            ReconstructionVariables::Conservative
        && reconstruction != "eno3")
        throw std::runtime_error(
            "Переменные conservative доступны для реконструкции eno3"
        );

    if (!output.reconstruction_file.empty() && scheme != "rk3")
        throw std::runtime_error(
            "output.reconstruction_file доступен для rk3"
        );

    const bool semenov_transport =
        config.solver.linear() && scheme == "upwind";

    if (use_semenov
        && scheme != "kolgan"
        && scheme != "gkr"
        && !semenov_transport)
        throw std::runtime_error(
            "Для реконструкции Семёнова выберите "
            "kolgan, gkr или upwind для переноса"
        );

    if (scheme != "none"
        && (config.grid.cells == 0 || config.grid.cfl > 1))
        throw std::runtime_error(
            "Для сеточной схемы нужны grid.cells и CFL не больше 1"
        );
}

} // namespace

Config DataManager::read_config(const std::string& config_path) {
    YAML::Node root = YAML::LoadFile(config_path);

    const bool modular = bool(root["tasks"]);

    if (modular)
        root = expand_config(root);

    Config config;

    config.problem = read_problem(root);

    if (!modular)
        apply_test(root, config.problem);

    config.solver = read_method(root["method"]);

    if (config.solver.solver == "maccormack_2d") {

        read_cavity(root, config);

        config.output = read_output(root["output"]);

        if (root["output"]["save_every"])
            config.output.save_every =
                root["output"]["save_every"].as<std::size_t>();

        if (config.output.save_every == 0)
            throw std::runtime_error(
                "output.save_every должен быть положительным"
            );

        check_cavity(config);

        return config;
    }

    if (!config.solver.scalar())
        config.gas = read_gas(root["gas"]);

    config.initial =
        read_initial(root["initial"], config.solver);

    config.domain =
        read_domain(root["domain"], config.initial.profile.empty());

    config.grid = read_grid(root["grid"]);

    config.boundary =
        read_boundary(root["boundary"], config.solver.scalar());

    config.output = read_output(root["output"]);

    check_config(config);

    return config;
}

bool DataManager::validate_config(const std::string& config_path) {
    try {
        read_config(config_path);
        return true;
    } catch (const std::exception&) {
        return false;
    }
}