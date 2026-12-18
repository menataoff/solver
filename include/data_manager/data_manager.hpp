#pragma once

#include <string>
#include "state.hpp"
#include <map>

class DataManager {
public:
    DataManager() = default;

    void read_config(const std::string& config_path);
    bool validate_config(const std::string& config_path);
    std::map read_meta(const std::map& config);
    std::map read_meta(const std::map& config);
    std::map read_meta(const std::map& config);
    std::map read_meta(const std::map& config);
    std::map read_meta(const std::map& config);


    ~DataManager() = default;
};