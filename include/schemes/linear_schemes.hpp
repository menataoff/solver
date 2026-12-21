#pragma once

#include <string>

bool is_linear_scheme(const std::string& scheme);
bool needs_second_layer(const std::string& scheme);

// up и far лежат со стороны набегающего потока, down - с другой стороны грани.
double linear_flux_with_slope(double up, double slope, double c);
double linear_flux(double far, double up, double down, double c, const std::string& scheme);
