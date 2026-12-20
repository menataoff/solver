#pragma once

#include "data_manager/data_manager.hpp"
#include "grid/grid.hpp"

class Solver { //базовый класс над каждым сетоным солвером
public:
    explicit Solver(Config config); //kпо сути солверу надо знать только конфиг. сетку он сам создаст внутри себя в конструкторе
    virtual ~Solver() = default;

    void solve(); //решает задачу по параметрам из конфига
protected:
    virtual double stable_dt() const = 0; // допустимый шаг для текущего состояния
    virtual void update_grid(double dt) = 0; //каждый решатель по своему реализует метод обновления сетки
    //то есть там и реконструкция ячеек и обновление значений и вообще все. Единсвтенный нужный параметр по факту - время
    //dt  длительность шага

    void fill_ghost_cells(double time); //в базовом классе реализуется заполнение призрачных ячеек
    void save_results(double time); //вызывается внутри update_grid.
    //Теперь вызов планируется из solve(), после завершенного шага.
    //я считаю это архитектурно верным потому что результаты сохраняются в процессе решения, не надо хранить гигансткую матрицу 
    //в которой лежат значения x-t, а мы на каждом шаге по времени сохраняем
    //внутри save_results прихожит DataManager и сохраняет результаты
    double current_time() const;

    static bool is_valid_state(PrimitiveState state);

    Config config;
    Grid grid;
private:
    DataManager data_manager;
    double time = 0.0;
};
