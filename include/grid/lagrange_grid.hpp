#pragma once

#include <cstddef>
#include <vector>

struct LagrangeNode {
    double x;        // x_i^n
    double velocity; // скорость узла на текущем слое
};

struct LagrangeCell {
    double internal_energy; // e_i
    double pressure;        // p_i
    double viscosity;       // w_i
}; //плотность и объем определяются в lagrange grid ибо определяются геометрией сетки

class LagrangeGrid {
public:
    // Координаты N + 1 узлов и одинаковая масса h каждой из N ячеек.
    LagrangeGrid(std::vector<double> positions, double cell_mass);

    std::size_t size() const; // число ячеек
    double cell_mass() const;
    double node_mass(std::size_t index) const; // h внутри, h/2 на концах

    LagrangeNode& node(std::size_t index);
    const LagrangeNode& node(std::size_t index) const;
    LagrangeCell& cell(std::size_t index);
    const LagrangeCell& cell(std::size_t index) const;

    // Ячейка i лежит между узлами i и i + 1.
    double center(std::size_t index) const;
    double width(std::size_t index) const;           // x[i + 1] - x[i]
    double specific_volume(std::size_t index) const; // V = Δx / h
    double density(std::size_t index) const;         // ρ = h / Δx
    bool has_inverted_cells() const;                  // хотя бы одна Δx <= 0

private:
    std::vector<LagrangeNode> nodes;
    std::vector<LagrangeCell> cells;
    double mass; // шаг по массовой координате h
};
