#include "grid/grid_2d.hpp"

#include <cmath>
#include <stdexcept>

Grid2D::Grid2D(std::size_t nx, std::size_t ny, double length_x, double length_y)
    : nx(nx), ny(ny) {
    if (nx < 2 || ny < 2)
        throw std::invalid_argument("Нужно хотя бы два узла по каждой оси");
    if (nx > nodes.max_size() / ny)
        throw std::length_error("Слишком много узлов сетки");

    step_x = length_x / (nx - 1);
    step_y = length_y / (ny - 1);
    if (!std::isfinite(step_x) || !std::isfinite(step_y) || step_x <= 0 || step_y <= 0)
        throw std::invalid_argument("Некорректный шаг двумерной сетки");

    nodes.resize(nx * ny);
    fluxes_x.resize(nx * (ny - 1));
    fluxes_y.resize((nx - 1) * ny);
}

std::size_t Grid2D::size_x() const { return nx; }
std::size_t Grid2D::size_y() const { return ny; }

double Grid2D::dx() const { return step_x; }
double Grid2D::dy() const { return step_y; }

double Grid2D::x(std::size_t i) const {
    if (i >= nx) throw std::out_of_range("Индекс по x вне сетки");
    return i * step_x;
}

double Grid2D::y(std::size_t j) const {
    if (j >= ny) throw std::out_of_range("Индекс по y вне сетки");
    return j * step_y;
}

static std::size_t index_2d(std::size_t i, std::size_t j, std::size_t width, std::size_t height) {
    if (i >= width || j >= height) throw std::out_of_range("Индекс вне двумерной сетки");
    return j * width + i;
}

ConservativeState2D& Grid2D::node(std::size_t i, std::size_t j) {
    return nodes[index_2d(i, j, nx, ny)];
}

const ConservativeState2D& Grid2D::node(std::size_t i, std::size_t j) const {
    return nodes[index_2d(i, j, nx, ny)];
}

Flux2D_x& Grid2D::flux_x(std::size_t i, std::size_t j) {
    return fluxes_x[index_2d(i, j, nx, ny - 1)];
}

const Flux2D_x& Grid2D::flux_x(std::size_t i, std::size_t j) const {
    return fluxes_x[index_2d(i, j, nx, ny - 1)];
}

Flux2D_y& Grid2D::flux_y(std::size_t i, std::size_t j) {
    return fluxes_y[index_2d(i, j, nx - 1, ny)];
}

const Flux2D_y& Grid2D::flux_y(std::size_t i, std::size_t j) const {
    return fluxes_y[index_2d(i, j, nx - 1, ny)];
}

//height в index_2d можно сказать не нужен, но уже поздно переделывать
