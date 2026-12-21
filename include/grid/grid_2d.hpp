#pragma once

#include "state/state.hpp"

#include <cstddef>
#include <vector>

class Grid2D {
public:
    Grid2D(std::size_t nx, std::size_t ny, double length_x, double length_y);

    std::size_t size_x() const;
    std::size_t size_y() const;

    double dx() const;
    double dy() const;

    double x(std::size_t i) const;
    double y(std::size_t j) const;

    ConservativeState2D& node(std::size_t i, std::size_t j);
    const ConservativeState2D& node(std::size_t i, std::size_t j) const; // node[i][j] = nodes[j*nx + i]

    // для ячейки (i,j) потоки слева и справа имеют индексы (i,j) и (i+1,j)
    Flux2D_x& flux_x(std::size_t i, std::size_t j);
    const Flux2D_x& flux_x(std::size_t i, std::size_t j) const;
    // снизу и сверху — (i,j) и (i,j+1)
    Flux2D_y& flux_y(std::size_t i, std::size_t j);
    const Flux2D_y& flux_y(std::size_t i, std::size_t j) const;
private:
    std::size_t nx;
    std::size_t ny;

    double step_x;
    double step_y;

    std::vector<ConservativeState2D> nodes; //храним сетку в одномерном веторе
    std::vector<Flux2D_x> fluxes_x;
    std::vector<Flux2D_y> fluxes_y;
};
