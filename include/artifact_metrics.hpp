#pragma once

#include "exact_riemann_solver.hpp"
#include "finite_volume.hpp"

#include <optional>

// Дешёвые измерения одного принятого слоя для временных рядов части 6.
struct ArtifactMetrics {
    double tv_density = 0.0;
    double center_energy = 0.0;
    double max_u_minus_one = 0.0;
    double max_p_minus_one = 0.0;
    std::optional<double> star_pressure_span;
    std::optional<double> star_pressure_error;
};

// solution == nullptr означает гладкую периодическую энтропийную волну.
// Для теста Торо передаётся найденное точное решение того же разрыва.
ArtifactMetrics measure_artifacts(const Grid1D& grid, double gamma, double x0, double time,
                                  const RiemannSolution* solution);
