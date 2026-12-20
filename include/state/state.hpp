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

ConservativeState to_conservative(const PrimitiveState& state);
PrimitiveState to_primitive(const ConservativeState& state);

bool is_valid_state(const PrimitiveState& state);
ConservativeState balance(const ConservativeState& old, const Flux& left, const Flux& right, double dt_dx);
