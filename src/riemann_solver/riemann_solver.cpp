#include "riemann_solver/riemann_solver.hpp"
#include "physics/physics.hpp"
#include "data_manager/config.hpp"
#include <stdexcept>

#include <cmath>
#include <algorithm>

RiemannSolver::RiemannSolver(const SolverConfig& config)
    : max_iterations(config.max_iterations_pressure), tolerance(config.epsilon_pressure) {
    const auto& name = config.riemann_solver;
    if (name == "exact") method = Method::Exact;
    else if (name == "hll") method = Method::Hll;
    else if (name == "hllc") method = Method::Hllc;
    else if (name == "roe") method = Method::Roe;
    else if (name == "osher") method = Method::Osher;
    else throw std::invalid_argument("Неизвестный решатель здаачи Римана");
}

Flux RiemannSolver::compute_flux(PrimitiveState left, PrimitiveState right) {
    if (!is_valid_state(left) || !is_valid_state(right))
        throw std::runtime_error("Некорректное состояние газа на грани");

    switch (method) {
        case Method::Exact: return exact_flux(left, right);
        case Method::Hll:   return hll_flux(left, right);
        case Method::Hllc:  return hllc_flux(left, right);
        case Method::Roe:   return roe_flux(left, right);
        case Method::Osher: return osher_flux(left, right);
    }
    throw std::logic_error("Неизвестный метод расчёта потока");
}

Flux RiemannSolver::exact_flux(PrimitiveState left, PrimitiveState right) {
    const auto solution = solve(left, right);
    const auto state = sample(solution, 0);
    if (solution.vacuum && state.density == 0 && state.pressure == 0) return {};
    if (!is_valid_state(state)) throw std::runtime_error("Некорректное решение задачи Римана");
    return physical_flux(state);
}

double RiemannSolver::acoustic_pressure_guess(PrimitiveState left, PrimitiveState right) {
    double a_l = sound_speed(left);
    double a_r = sound_speed(right);
    double Z_l = left.density * a_l;
    double Z_r = right.density * a_r;
    double numerator = left.pressure*Z_r + right.pressure*Z_l + (left.velocity - right.velocity) * Z_l * Z_r;
    double denominator = Z_l + Z_r;
    return numerator/denominator;
}

double RiemannSolver::two_shock_pressure_guess(PrimitiveState left, PrimitiveState right) {
    double gamma = env.gamma;
    double p_help = acoustic_pressure_guess(left, right);
    double m_l = std::sqrt((left.density / 2) * ((gamma + 1)*p_help + (gamma - 1) * left.pressure));
    double m_r = std::sqrt((right.density / 2) * ((gamma + 1)*p_help + (gamma - 1) * right.pressure));
    double numerator = (m_l * m_r * (left.velocity - right.velocity) + m_r*left.pressure + m_l*right.pressure);
    double denominator = m_l + m_r;
    return numerator / denominator;
}

double RiemannSolver::guessp(PrimitiveState left, PrimitiveState right) { // Начальное приближение для метода Ньютона
    double p_min = std::min(left.pressure, right.pressure);
    double p_max = std::max(left.pressure, right.pressure);
    double p_lin = acoustic_pressure_guess(left, right);
    if (p_max / p_min <= 2 && p_min <= p_lin && p_lin <= p_max) {
        return p_lin;
    } else if (p_lin < p_min) {
        return two_rarefaction_pressure_guess(left, right);
    }
    return two_shock_pressure_guess(left, right);
}

double RiemannSolver::find_star_pressure(PrimitiveState left, PrimitiveState right) {

    auto F = [](double p_star, PrimitiveState left, PrimitiveState right) { return wave_function(p_star, left) + wave_function(p_star, right) + right.velocity - left.velocity; };
    auto F_derivative = [](double p_star, PrimitiveState left, PrimitiveState right) { return wave_function_derivative(p_star, left) + wave_function_derivative(p_star, right); };

    double p_old = guessp(left, right);
    for (std::size_t iter = 0; iter < max_iterations; ++iter) {
        double p_new = p_old - F(p_old, left, right) / F_derivative(p_old, left, right);
        if (p_new <= 0) {
            p_old = two_rarefaction_pressure_guess(left, right);
            continue;
        }

        double error = 2 * std::abs(p_new - p_old) / (p_new + p_old);
        if (error < tolerance) {
            return p_new;
        }
        p_old = p_new;
    }

    return p_old;
}

double RiemannSolver::find_star_velocity(double star_pressure, PrimitiveState left, PrimitiveState right) {
    return 0.5 * (right.velocity + left.velocity + wave_function(star_pressure, right) - wave_function(star_pressure, left));
}

double RiemannSolver::find_star_density(double star_pressure, PrimitiveState state) {
    const double ratio = star_pressure / state.pressure;

    // УВ звездное давление больше давления состояния, то есть за волной давление больше
    if (star_pressure > state.pressure) {
        const double beta = (env.gamma - 1) / (env.gamma + 1);
        return state.density * (ratio + beta) / (1 + beta * ratio); // из адиабаты гюгонио
    }

    return state.density * std::pow(ratio, 1.0 / env.gamma); // из обычной адиабаты
}

Wave RiemannSolver::find_wave(PrimitiveState state, PrimitiveState star_state, WaveDirection direction) {
    const double sigma = (direction == WaveDirection::Right) ? 1.0 : -1.0; //-1 - левая, 1 - правая
    const double gamma = env.gamma;
    if (star_state.pressure > state.pressure) { // УВ
        ShockWave wave;
        double shock_speed = state.velocity + sigma*sound_speed(state)*std::sqrt(((gamma + 1) * (star_state.pressure / state.pressure) + gamma - 1) / (2*gamma));
        wave.shock_speed = shock_speed;
        return wave;
    }
    RarefactionWave wave;
    double head_speed = state.velocity + sigma*sound_speed(state);
    double tail_speed = star_state.velocity + sigma*sound_speed(star_state);
    wave.head_speed = head_speed;
    wave.tail_speed = tail_speed;
    return wave;
}

RiemannSolution RiemannSolver::solve(PrimitiveState left, PrimitiveState right) {
    RiemannSolution sol{}; //состояния инициилизировались нулевыми значениями
    sol.left_state = left;
    sol.right_state = right;

    sol.vacuum = has_vacuum(left, right);
    if (sol.vacuum) {
        const double a_l = sound_speed(left);
        const double a_r = sound_speed(right);
        sol.left_wave = RarefactionWave{left.velocity - a_l, left.velocity + 2 * a_l / (env.gamma - 1)};
        sol.right_wave = RarefactionWave{right.velocity + a_r, right.velocity - 2 * a_r / (env.gamma - 1)};
        return sol;
        //звездных состояний по сути не существует, их не определяем
    }

    double p_star = find_star_pressure(left, right);
    double u_star = find_star_velocity(p_star, left, right);
    double left_rho_star = find_star_density(p_star, left);
    double right_rho_star = find_star_density(p_star, right);

    PrimitiveState star_left_state{left_rho_star, u_star, p_star};
    PrimitiveState star_right_state{right_rho_star, u_star, p_star};
    //мы заранее даем функции знать левая волна или правая. то есть мы тут определяем левая волна или правая (описываем обе)
    //и даем каждой направление (левая все равно может бежать вправо и правая вправо)
    Wave left_wave = find_wave(left, star_left_state, WaveDirection::Left);
    Wave right_wave = find_wave(right, star_right_state, WaveDirection::Right);

    sol.star_left_state = star_left_state;
    sol.star_right_state = star_right_state;
    sol.left_wave = left_wave;
    sol.right_wave = right_wave;

    return sol;
}

//sample определяет состояние вдоль автомодельной переменной
PrimitiveState RiemannSolver::sample(const RiemannSolution& solution, double S) {
    //если у нас вакуум то точно имеется две ВР. Если S <= скорости головы левой волны, то это левый исходный газ, иначе
    //если меньше скорости хвоста левой ВР, это веер разрежения и вызвается sample_fan
    //аналогично для правой волны
    if (solution.vacuum) {
        const auto& left = std::get<RarefactionWave>(solution.left_wave);
        const auto& right = std::get<RarefactionWave>(solution.right_wave);
        if (S <= left.head_speed) return solution.left_state;
        if (S < left.tail_speed) return sample_inside_rarefaction(solution.left_state, WaveDirection::Left, S);
        if (S >= right.head_speed) return solution.right_state;
        if (S > right.tail_speed) return sample_inside_rarefaction(solution.right_state, WaveDirection::Right, S);
        return {};
    }

    //если автомод переменная меньше звездной скорости, то это означает что мы наблюдаем за газом слева от контактного разрыва
    //там либо УВ либо ВР, надо определить состояние газа
    //get_if - если левая волна - УВ, то если S <= скорости УВ, то это левый исходный газ,иначе звездное состояние
    if (S <= solution.star_left_state.velocity) {
        if (const auto* shock = std::get_if<ShockWave>(&solution.left_wave)) {
            return S <= shock->shock_speed ? solution.left_state : solution.star_left_state;
        }
        //если не УВ, значит ВР. Если S <= скорости головы, то левый исходный, больше скорости хвоста - левая звездная, иначе
        //мы внутри веера, вызывается sample_fan
        const auto& fan = std::get<RarefactionWave>(solution.left_wave);
        if (S <= fan.head_speed) return solution.left_state;
        if (S >= fan.tail_speed) return solution.star_left_state;
        return sample_inside_rarefaction(solution.left_state, WaveDirection::Left, S);
    }
    //далее логика зеркальная
    if (const auto* shock = std::get_if<ShockWave>(&solution.right_wave)) {
        return S >= shock->shock_speed ? solution.right_state : solution.star_right_state;
    }

    const auto& fan = std::get<RarefactionWave>(solution.right_wave);
    if (S >= fan.head_speed) return solution.right_state;
    if (S <= fan.tail_speed) return solution.star_right_state;
    return sample_inside_rarefaction(solution.right_state, WaveDirection::Right, S);
}
