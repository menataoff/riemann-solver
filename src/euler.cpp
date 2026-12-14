#include "euler.hpp"

#include <cmath>
#include <stdexcept>

namespace {

void check_gamma(double gamma) {
    if (!std::isfinite(gamma) || gamma <= 1.0) {
        throw std::domain_error("gamma must be finite and greater than 1");
    }
}

void check_primitive(const PrimitiveState& w) {
    if (!std::isfinite(w.rho) || !std::isfinite(w.u) || !std::isfinite(w.p)
        || w.rho <= 0.0 || w.p <= 0.0) {
        throw std::domain_error("rho and p must be positive and rho, u, p must be finite");
    }
}

} // namespace

ConservativeState to_conservative(const PrimitiveState& w, double gamma) {
    check_gamma(gamma);
    check_primitive(w);
    const double momentum = w.rho * w.u;
    const double energy = w.p / (gamma - 1.0) + 0.5 * w.u * momentum;
    if (!std::isfinite(momentum) || !std::isfinite(energy)) {
        throw std::domain_error("non-finite conservative state");
    }
    return {w.rho, momentum, energy};
}

PrimitiveState to_primitive(const ConservativeState& q, double gamma) {
    check_gamma(gamma);
    if (!std::isfinite(q.rho) || q.rho <= 0.0) {
        throw std::domain_error("density must be positive and finite");
    }
    const double u = q.momentum / q.rho;
    // Вычитаем кинетическую энергию, чтобы восстановить давление идеального газа.
    const double p = (gamma - 1.0) * (q.energy - 0.5 * u * q.momentum);
    const PrimitiveState w{q.rho, u, p};
    check_primitive(w);
    return w;
}

Flux euler_flux(const PrimitiveState& w, double gamma) {
    const ConservativeState q = to_conservative(w, gamma);
    return {q.momentum, q.momentum * w.u + w.p, (q.energy + w.p) * w.u};
}

ConservativeState update_by_flux(const ConservativeState& q, const Flux& left,
                                 const Flux& right, double dt_over_dx) {
    return {q.rho      - dt_over_dx * (right.mass     - left.mass),
            q.momentum - dt_over_dx * (right.momentum - left.momentum),
            q.energy   - dt_over_dx * (right.energy   - left.energy)};
}
