#pragma once

#include "grid_options.hpp"

struct BoundaryWeights {
    double inside;
    double target;

    double value(double interior_value, double prescribed_value) const {
        return inside * interior_value + target * prescribed_value;
    }
};

// Односторонняя производная по внешней нормали (W_edge - W_inside) / distance.
BoundaryWeights boundary_weights(const BoundaryCondition& boundary, double distance);

struct ViscousPressure {
    double pressure = 0.0;
    double speed = 0.0; // Производная добавочного давления по сжатию, делённая на rho.
};

ViscousPressure viscous_pressure(const ArtificialViscosity& viscosity, double density,
                                 double sound_speed, double compression);
