#pragma once

struct EnvironmentProperties {
    double gamma = 1.4; //значнеие по умолчанию, меняется при чтении конфига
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

//мб потом можно добавить шаблоны
ConservativeState2D to_conservative(const PrimitiveState2D& state);
PrimitiveState2D to_primitive(const ConservativeState2D& state);
ConservativeState to_conservative(const PrimitiveState& state);
PrimitiveState to_primitive(const ConservativeState& state);

bool is_valid_state(const PrimitiveState& state);
bool is_valid_state(const PrimitiveState2D& state);

ConservativeState balance(const ConservativeState& old, const Flux& left, const Flux& right, double dt_dx);
ConservativeState2D balance(const ConservativeState2D& old,
                            const Flux2D_x& left, const Flux2D_x& right,
                            const Flux2D_y& bottom, const Flux2D_y& top,
                            double dt_dx, double dt_dy);
