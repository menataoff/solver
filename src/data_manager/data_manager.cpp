#include "data_manager/data_manager.hpp"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace fs = std::filesystem;

namespace {

fs::path output_path(const fs::path& path, bool overwrite) {
    if (overwrite) return path;

    fs::path result = path;
    int index = 1;
    while (fs::exists(result)) {
        std::string suffix = " (" + std::to_string(index++) + ")";
        result = path.parent_path() / (path.stem().string() + suffix + path.extension().string());
    }
    return result;
}

void write_csv(std::ostream& out, const std::vector<SolutionPoint>& data) {
    out << std::setprecision(16);
    if (!data.empty() && data.front().scalar) {
        out << "x,q\n";
        for (const auto& point : data) out << point.x << ',' << point.state.density << '\n';
        return;
    }
    out << "x,rho,u,p\n";
    for (const auto& point : data) {
        const auto& state = point.state;
        out << point.x << ',' << state.density << ',' << state.velocity << ',' << state.pressure << '\n';
    }
}

void write_csv(std::ostream& out, const std::vector<SolutionPoint2D>& data) {
    out << std::setprecision(16) << "x,y,rho,u,v,p\n";
    for (const auto& point : data) {
        const auto& state = point.state;
        out << point.x << ',' << point.y << ',' << state.density << ','
            << state.velocity_x << ',' << state.velocity_y << ',' << state.pressure << '\n';
    }
}

} // namespace

void DataManager::log(const std::string& message) {
    std::clog << message << '\n';
}

std::string DataManager::save_csv(const std::string& path, const std::vector<SolutionPoint>& data,
                                  bool overwrite) {
    return save_csv(path, overwrite, [&](std::ostream& out) { write_csv(out, data); });
}

std::string DataManager::save_csv(const std::string& path, bool overwrite,
                                  const std::function<void(std::ostream&)>& write) {
    fs::path file = output_path(path, overwrite);
    if (file.has_parent_path()) fs::create_directories(file.parent_path());

    std::ofstream out(file);
    if (!out) throw std::runtime_error("Не удалось открыть " + file.string());
    write(out);
    out.close();
    if (!out) throw std::runtime_error("Не удалось записать " + file.string());
    return file.string();
}

void DataManager::write_output(const OutputConfig& output, const std::vector<SolutionPoint>& data) {
    if (output.console_output) {
        write_csv(std::cout, data);
        return;
    }

    std::string path = save_csv(output.file, data, output.overwrite);
    log("Результат сохранён в " + path);
}

void DataManager::write_output(const OutputConfig& output, const std::vector<SolutionPoint2D>& data) {
    if (output.console_output) write_csv(std::cout, data);
    else log("Результат сохранён в " + save_csv(output.file, output.overwrite,
        [&](std::ostream& out) { write_csv(out, data); }));
}

void DataManager::append_solution(const std::string& folder, int run_id,
                                  const std::vector<SolutionPoint>& points) {

    fs::create_directories(folder);
    std::string path = folder + "/solutions.csv";
    bool new_file = !fs::exists(path) || fs::file_size(path) == 0;

    std::ofstream out(path, std::ios::app);

    if (!out)
        throw std::runtime_error("Не удалось открыть " + path);
    out << std::setprecision(17);

    if (new_file)
        out << "run_id,x_left,x_right,x,rho,u,p,q\n";
    for (const auto& point : points) {
        out << run_id << ',' << point.x_left << ',' << point.x_right << ',' << point.x << ',';
        if (point.scalar)
            out << ",,," << point.state.density << '\n';
        else
            out << point.state.density << ',' << point.state.velocity << ',' << point.state.pressure << ",\n";
    }

    out.close();
    if (!out) throw std::runtime_error("Не удалось записать " + path);
}

void DataManager::append_stats(const std::string& folder, int run_id,
                               const Config& config, const Statistics& stats,
                               const reconstruction::SemenovPasses& passes) {

    // создание папки
    fs::create_directories(folder);

    std::string path = folder + "/stats.csv";

    bool new_file = !fs::exists(path) || fs::file_size(path) == 0;

    // открытие файла
    std::ofstream out(path, std::ios::app);

    if (!out)
        throw std::runtime_error("Не удалось открыть " + path);

    out << std::setprecision(17);

    // заголовок таблицы
    if (new_file)
        out << "run_id,scheme,flux,reconstruction,N,CFL,t_end,cpu_s,steps,TV_growth,passes_total,passes_max,negative_predictor,recon_s,char_s,flux_s\n";

    // определение решателя
    std::string flux = config.solver.riemann_solver;

    if (config.problem.scalar() || config.solver.cross())
        flux = "none";

    // основные параметры расчета
    out << run_id << ","
        << config.solver.solver << ","
        << flux << ","
        << config.solver.reconstruction << ","
        << config.grid.cells << ","
        << config.grid.cfl << ","
        << config.output.sample_time << ","
        << stats.cpu_s << ","
        << stats.steps << ",";

    // прирост полной вариации
    if (config.problem.linear())
        out << stats.tv_growth;

    out << ",";

    // количество проходов Семенова
    if (config.solver.semenov())
        out << passes.total << "," << passes.maximum;
    else
        out << ",";

    out << ',' << stats.negative_predictor << ',' << stats.recon_s
        << ',' << stats.char_s << ',' << stats.flux_s << '\n';

    out.close();

    if (!out)
        throw std::runtime_error("Не удалось записать " + path);
}
