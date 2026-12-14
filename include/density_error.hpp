#pragma once

#include "finite_volume.hpp"

struct DensityComparison {
    std::vector<double> exact_averages; // Та же нумерация физических ячеек, что у Grid1D.
    double l1_error = 0.0;
    double tv_numerical = 0.0;
    double tv_exact = 0.0;

    double tv_excess() const { return tv_numerical - tv_exact; }
};

double density_total_variation(const Grid1D& grid);

DensityComparison compare_density(const Grid1D& grid, const PrimitiveState& left,
                                  const PrimitiveState& right, double gamma,
                                  double discontinuity, double time);
