#include "grid/grid.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

Grid::Grid(std::vector<double> faces, std::size_t ghost_count)
    : faces(std::move(faces)), cell_count(0), ghost_count(ghost_count) {
    if (this->faces.size() < 2) throw std::invalid_argument("Сетке нужны хотя бы две грани");
    for (std::size_t i = 0; i < this->faces.size(); ++i) {
        if (!std::isfinite(this->faces[i]) || (i && (!std::isfinite(this->faces[i] - this->faces[i - 1])
                || this->faces[i] <= this->faces[i - 1])))
            throw std::invalid_argument("Координаты граней должны возрастать");
    }
    cell_count = this->faces.size() - 1;
    if (cell_count > cells.max_size() || ghost_count > (cells.max_size() - cell_count) / 2)
        throw std::length_error("Слишком много фиктивных ячеек");
    cells.resize(cell_count + 2 * ghost_count);
    fluxes.resize(cell_count + 1);
}

std::size_t Grid::size() const { return cell_count; }
std::size_t Grid::ghost_layers() const { return ghost_count; }

Cell& Grid::cell(std::size_t index) {
    if (index >= cell_count) throw std::out_of_range("Номер физической ячейки вне сетки");
    return cells[ghost_count + index];
}

const Cell& Grid::cell(std::size_t index) const {
    if (index >= cell_count) throw std::out_of_range("Номер физической ячейки вне сетки");
    return cells[ghost_count + index];
}

Cell& Grid::left_ghost(std::size_t layer) {
    if (layer >= ghost_count) throw std::out_of_range("Номер слоя фиктивных ячеек вне сетки");
    return cells[ghost_count - 1 - layer];
}

const Cell& Grid::left_ghost(std::size_t layer) const {
    if (layer >= ghost_count) throw std::out_of_range("Номер слоя фиктивных ячеек вне сетки");
    return cells[ghost_count - 1 - layer];
}

Cell& Grid::right_ghost(std::size_t layer) {
    if (layer >= ghost_count) throw std::out_of_range("Номер слоя фиктивных ячеек вне сетки");
    return cells[ghost_count + cell_count + layer];
}

const Cell& Grid::right_ghost(std::size_t layer) const {
    if (layer >= ghost_count) throw std::out_of_range("Номер слоя фиктивных ячеек вне сетки");
    return cells[ghost_count + cell_count + layer];
}

Flux& Grid::flux(std::size_t face_index) { return fluxes.at(face_index); }
const Flux& Grid::flux(std::size_t face_index) const { return fluxes.at(face_index); }

double Grid::left_face(std::size_t index) const {
    if (index >= cell_count) throw std::out_of_range("Номер физической ячейки вне сетки");
    return faces[index];
}

double Grid::right_face(std::size_t index) const {
    if (index >= cell_count) throw std::out_of_range("Номер физической ячейки вне сетки");
    return faces[index + 1];
}

double Grid::face(std::size_t index) const { return faces.at(index); }

double Grid::center(std::size_t index) const {
    return 0.5 * (left_face(index) + right_face(index));
}

double Grid::width(std::size_t index) const {
    return right_face(index) - left_face(index);
}
