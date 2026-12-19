#pragma once

#include "state/state.hpp"

#include <cstddef>
#include <vector>

struct Cell {
    ConservativeState c_state; // среднее по объему консервативное состояние
};

class Grid {
public:
    Grid(std::vector<double> faces, std::size_t ghost_count);

    std::size_t size() const;
    std::size_t ghost_layers() const;

    Cell& cell(std::size_t index);
    const Cell& cell(std::size_t index) const;
    Cell& left_ghost(std::size_t layer);
    const Cell& left_ghost(std::size_t layer) const;
    Cell& right_ghost(std::size_t layer);
    const Cell& right_ghost(std::size_t layer) const;
    Flux& flux(std::size_t face_index);
    const Flux& flux(std::size_t face_index) const;

    double left_face(std::size_t index) const;
    double right_face(std::size_t index) const;
    double face(std::size_t index) const;
    double center(std::size_t index) const;
    double width(std::size_t index) const;
private:
    std::vector<Cell> cells; // физические и призрачные ячейки
    std::vector<double> faces; // грани физических ячеек
    std::vector<Flux> fluxes; // по одному потоку на физическую грань
    std::size_t cell_count;
    std::size_t ghost_count;
};
