#pragma once

#include "config.hpp"

#include <vector>

struct SolutionPoint {
    double x;
    PrimitiveState state;
    bool scalar = false;
    double x_left = 0.0;
    double x_right = 0.0;
};

class DataManager {
public:
    Config read_config(const std::string& config_path);
    bool validate_config(const std::string& config_path);

    void log(const std::string& message);
    void write_output(const OutputConfig& output, const std::vector<SolutionPoint>& data);
    std::string save_csv(const std::string& path, const std::vector<SolutionPoint>& data,
                         bool overwrite = false);
};
