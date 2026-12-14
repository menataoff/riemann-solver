#pragma once

#include "state.hpp"

enum class BoundaryType { Transmissive, Dirichlet, Neumann, Robin, Periodic };
enum class BoundaryField { State, Velocity, Pressure };

struct BoundaryCondition {
    BoundaryType type = BoundaryType::Transmissive;
    // Значения W, внешние производные или правые части alpha*W + beta*dW/dn.
    PrimitiveState target;
    double alpha = 0.0;
    double beta = 0.0;
    BoundaryField field = BoundaryField::State; // Для лагранжевой границы выбирается одна величина.

    bool copies_interior() const {
        return type == BoundaryType::Transmissive
            || (type == BoundaryType::Neumann && target.rho == 0.0 && target.u == 0.0 && target.p == 0.0);
    }
};

struct ArtificialViscosity {
    bool enabled = false;
    double linear = 0.1;
    double quadratic = 1.0;

    bool active() const { return enabled && (linear > 0.0 || quadratic > 0.0); }
};

struct GridOptions {
    BoundaryCondition left;
    BoundaryCondition right;
    ArtificialViscosity viscosity;
};
