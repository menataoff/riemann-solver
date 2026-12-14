#include "grid_physics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

BoundaryWeights boundary_weights(const BoundaryCondition& boundary, double distance) {
    if (boundary.type == BoundaryType::Dirichlet) return {0.0, 1.0};
    if (boundary.type == BoundaryType::Neumann) return {1.0, distance};
    if (boundary.type != BoundaryType::Robin) throw std::invalid_argument("boundary has no prescribed value");

    const double alpha_distance = boundary.alpha * distance;
    const double denominator = boundary.beta + alpha_distance;
    const double scale = std::max(std::abs(boundary.beta), std::abs(alpha_distance));
    if (!std::isfinite(denominator)
        || std::abs(denominator) <= 8.0 * std::numeric_limits<double>::epsilon() * scale) {
        throw std::invalid_argument("singular Robin condition: beta + alpha*distance must be nonzero");
    }
    return {boundary.beta / denominator, distance / denominator};
}

ViscousPressure viscous_pressure(const ArtificialViscosity& viscosity, double density,
                                 double sound_speed, double compression) {
    if (!viscosity.active() || compression <= 0.0) return {};
    const double linear = viscosity.linear * sound_speed;
    const double quadratic = viscosity.quadratic * compression;
    const double pressure = (linear + quadratic) * compression * density;
    const double speed = linear + 2.0 * quadratic;
    if (!std::isfinite(pressure) || !std::isfinite(speed)) {
        throw std::domain_error("non-finite artificial viscosity");
    }
    return {pressure, speed};
}
