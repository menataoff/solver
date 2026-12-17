#pragma once

struct EnviromentProperties {
    double gamma;
    // мб в будущем добавим другие параметры среды
};

struct PrimitiveState {
    double density;
    double velosity;
    double pressure;
};

struct ConservativeState {
    double density;
    double momentum; //rho u
    double energy; //rho E
};

struct Flux {
    double mass_flux; //rho u
    double momentum_flux; //rho u**2 + p
    double energy_flux; //(rho E + p)u
};

ConservativeState to_conservative(PrimitiveState primitive_state);
PrimitiveState to_primitive(ConservativeState conservative_state);