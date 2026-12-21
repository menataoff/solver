#pragma once

struct EnvironmentProperties {
    double gamma = 1.4; //значнеие по умолчанию, меняется при чтении конфига
    double g_x = 0.0;
    double g_y = 0.0;
    double mu = 0.0; // динамическая вязкость
};

extern EnvironmentProperties env;

struct PrimitiveState {
    double density;
    double velocity;
    double pressure;
};

struct ConservativeState {
    double density;
    double momentum; // rho u
    double energy;   // rho E
};

struct Flux {
    double mass_flux;     // rho u
    double momentum_flux; // rho u^2 + p
    double energy_flux;   // (rho E + p) u
};

//для мак кормака у нас течение изотермичесское, поэтому c^2 = R*T, это снимает одну из переменных
//итого  уравнение U_t + F_x + G_y = S, S - вектор истончиков ()сила тяжести +
//члены с вязкостью и вторыми производными
//с учетом всего выше у нас теперь состояния примитивные - изотермические

struct ConservativeState2D {
    double density;
    double momentum_x; // rho u
    double momentum_y; // rho v
    double energy;     // rho E
};

struct PrimitiveState2D {
    double density;
    double velocity_x;
    double velocity_y;
    double pressure;
};

struct Flux2D_x {
    double rho_u; //денсити и велосити слишком долго писать - потом переделать везде на rho, u, p
    double rho_u2_plus_p; // поток x-импульса через вертикальную грань
    double rho_uv;        // поток y-импульса через вертикальную грань
    double energy_flux;   // (rho E + p) u
};

struct Flux2D_y {
    double rho_v;
    double rho_uv;        // поток x-импульса через горизонтальную грань
    double rho_v2_plus_p; // поток y-импульса через горизонтальную грань
    double energy_flux;   // (rho E + p) v
};

// при изотерме источники меняют только две компоненты импульса, поэтому две остаются нулевые
//из за того что при помози изотермы мы исключили 4 переменную, нужно только 3 и все переходит
//в 3-мерие. Но для общности мы сделали 4 перменные, для веектора истоничков будет просто 2 нулевые компоненты
//объемные силы тоже учитываем
struct Sources2D {
    double s_0 = 0.0; //по сути всегда 0. Для векторных операций лучше его тоже сделать 4Д
    double s_1 = 0.0; // rho g_x + mu L_x
    double s_2 = 0.0; // rho g_y + mu L_y
    double s_3 = 0.0; // энергия
};
//это и есть вектор источников. он будет подаваться в balance() и так предиктор и корректор и будут обновляться.

//мб потом можно добавить шаблоны
ConservativeState2D to_conservative(const PrimitiveState2D& state);
PrimitiveState2D to_primitive(const ConservativeState2D& state);
ConservativeState to_conservative(const PrimitiveState& state);
PrimitiveState to_primitive(const ConservativeState& state);
PrimitiveState2D to_isothermal(const ConservativeState2D& state, double c);

bool is_valid_state(const PrimitiveState& state);
bool is_valid_state(const PrimitiveState2D& state);

ConservativeState balance(const ConservativeState& old, const Flux& left, const Flux& right, double dt_dx);
ConservativeState2D balance(const ConservativeState2D& old,
                            const Flux2D_x& left, const Flux2D_x& right,
                            const Flux2D_y& bottom, const Flux2D_y& top,
                            double dt, double dx, double dy,
                            const Sources2D& source = {}); //тут по сути и есть функция для предиктора и корректора
