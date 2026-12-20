#include "grid/lagrange_grid.hpp"

#include <cmath>
#include <stdexcept>

LagrangeGrid::LagrangeGrid(std::vector<double> positions, double cell_mass)
    : mass(cell_mass) {
    if (positions.size() < 2)
        throw std::invalid_argument("Сетке нужны хотя бы два узла");
    if (!std::isfinite(mass) || mass <= 0)
        throw std::invalid_argument("Масса ячейки должна быть положительной");

    nodes.reserve(positions.size());
    for (double x : positions) nodes.push_back({x, 0.0});
    cells.resize(nodes.size() - 1);

    if (has_inverted_cells())
        throw std::invalid_argument("Координаты узлов должны быть конечными и возрастать");
}

std::size_t LagrangeGrid::size() const { return cells.size(); }
double LagrangeGrid::cell_mass() const { return mass; }

double LagrangeGrid::node_mass(std::size_t index) const {
    if (index >= nodes.size()) throw std::out_of_range("Номер узла вне сетки");
    return (index == 0 || index == size()) ? 0.5 * mass : mass;
}

LagrangeNode& LagrangeGrid::node(std::size_t index) { return nodes.at(index); }
const LagrangeNode& LagrangeGrid::node(std::size_t index) const { return nodes.at(index); }

LagrangeCell& LagrangeGrid::cell(std::size_t index) { return cells.at(index); }
const LagrangeCell& LagrangeGrid::cell(std::size_t index) const { return cells.at(index); }

double LagrangeGrid::center(std::size_t index) const {
    return node(index).x + 0.5 * width(index);
}

double LagrangeGrid::width(std::size_t index) const {
    return node(index + 1).x - node(index).x;
}

double LagrangeGrid::specific_volume(std::size_t index) const {
    return width(index) / mass;
}

double LagrangeGrid::density(std::size_t index) const {
    const double dx = width(index);
    if (!std::isfinite(dx) || dx <= 0)
        throw std::domain_error("Нельзя вычислить плотность при некорректной ширине ячейки");
    return mass / dx;
}

bool LagrangeGrid::has_inverted_cells() const {
    for (std::size_t i = 0; i < size(); ++i) {
        const double dx = width(i);
        if (!std::isfinite(dx) || dx <= 0) return true;
    }
    return false;
}
