#pragma once

#include "grid_options.hpp"
#include "grid_scheme.hpp"
#include "riemann_flux_solver.hpp"

#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

struct Grid1D {
    double x_min;
    double dx;
    std::vector<ConservativeState> cells; // Только физические ячейки, слева направо.
    std::vector<double> faces{}; // Координаты граней, если профиль получен на неравномерной сетке.

    double face_x(std::size_t face) const { return faces.empty() ? x_min + face * dx : faces[face]; }
    double cell_width(std::size_t cell) const { return faces.empty() ? dx : faces[cell + 1] - faces[cell]; }
};

Grid1D make_riemann_grid(int cell_count, double x_min, double x_max, double discontinuity,
                         const PrimitiveState& left, const PrimitiveState& right, double gamma);

// Точные средние энтропийной волны из п. 4.2 на единичном периоде.
Grid1D make_entropy_grid(int n);

struct RunStatistics {
    double time = 0.0;
    std::size_t steps = 0;
    std::size_t replacements = 0;
};

// Получает только полностью проверенный и принятый слой после каждого шага.
// Отсутствие наблюдателя сохраняет прежний режим без промежуточного вывода.
using StepObserver = std::function<void(const Grid1D&, const RunStatistics&)>;

// При остановке сетка содержит последний принятый слой. В статистике остаются
// время и число завершённых шагов, а также все замены вплоть до места ошибки.
class EvolutionStopped : public std::runtime_error {
public:
    EvolutionStopped(const std::string& message, RunStatistics last)
        : std::runtime_error(message), statistics(last) {}

    RunStatistics statistics;
};

// Состояние сетки меняется только после проверки всех ячеек очередного слоя.
enum class GridBoundary { Transmissive, Periodic };

RunStatistics evolve(Grid1D& grid, const GridScheme& scheme, const RiemannFluxSolver& solver,
                     double gamma, double cfl, double output_time,
                     GridBoundary boundary = GridBoundary::Transmissive,
                     const StepObserver& observer = {});

RunStatistics evolve(Grid1D& grid, const GridScheme& scheme, const RiemannFluxSolver& solver,
                     double gamma, double cfl, double output_time, const GridOptions& options,
                     const StepObserver& observer = {});
