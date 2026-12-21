#pragma once

#include <string>

double linear_profile(double x, const std::string& profile);

double linear_average(double x_l, double x_r, double time,
                      double speed, const std::string& profile);