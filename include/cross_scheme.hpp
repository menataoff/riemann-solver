#pragma once

#include "finite_volume.hpp"

struct CrossCell {
    double mass;
    double internal_energy; // Удельная внутренняя энергия.
};

struct CrossGrid1D {
    std::vector<double> nodes;
    std::vector<double> velocity; // Скорость узлов в момент последнего принятого слоя.
    std::vector<CrossCell> cells;
};

CrossGrid1D make_cross_grid(const Grid1D& initial, double gamma);
RunStatistics evolve_cross(CrossGrid1D& grid, double gamma, double cfl, double output_time,
                           const GridOptions& options = {});

// Центры ячеек и границы для общего вывода и сравнения с точным профилем.
Grid1D cross_profile(const CrossGrid1D& grid, double gamma);
