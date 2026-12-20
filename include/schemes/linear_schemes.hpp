#pragma once

#include <string>
#include <vector>

double limiter(double r, const std::string& scheme);

void linear_step(const std::vector<double>& u,
                 std::vector<double>& next,
                 double c,
                 const std::string& scheme);