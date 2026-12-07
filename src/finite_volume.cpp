#include "finite_volume.hpp"
#include "euler.hpp"
#include "wave_function.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

Grid1D make_riemann_grid(int cell_count, double x_min, double x_max, double discontinuity,
                         const PrimitiveState& left, const PrimitiveState& right, double gamma) {
    if (cell_count <= 0 || !std::isfinite(x_min) || !std::isfinite(x_max)
        || !(x_min < discontinuity && discontinuity < x_max)) {
        throw std::invalid_argument("invalid grid or discontinuity outside the domain");
    }
    const ConservativeState q_left = to_conservative(left, gamma);
    const ConservativeState q_right = to_conservative(right, gamma);
    Grid1D grid{x_min, (x_max - x_min) / cell_count, {}};
    if (!std::isfinite(grid.dx) || grid.dx <= 0.0) throw std::invalid_argument("invalid cell width");
    grid.cells.reserve(cell_count);
    for (int i = 0; i < cell_count; ++i) {
        const double a = grid.face_x(i);
        const double b = grid.face_x(i + 1);
        if (b <= a) throw std::invalid_argument("cell faces coincide at this precision");
        if (b <= discontinuity) {
            grid.cells.push_back(q_left);
        } else if (a >= discontinuity) {
            grid.cells.push_back(q_right);
        } else {
            // Если разрыв внутри ячейки, интегрируем начальное Q по двум её частям.
            const double l = (discontinuity - a) / (b - a);
            const double r = (b - discontinuity) / (b - a);
            grid.cells.push_back({l*q_left.rho + r*q_right.rho,
                                  l*q_left.momentum + r*q_right.momentum,
                                  l*q_left.energy + r*q_right.energy});
        }
    }
    return grid;
}

Grid1D make_entropy_grid(int n) {
    if (n <= 0) throw std::invalid_argument("entropy grid needs a positive cell count");
    Grid1D grid{0.0, 1.0/n, {}};
    const double pi = std::acos(-1.0);
    // Интеграл синуса по ячейке равен значению в центре, умноженному
    // на sin(πΔx)/(πΔx). При постоянных u и p среднее Q линейно по ρ.
    const double factor = std::sin(pi * grid.dx) / (pi * grid.dx);
    for (int i = 0; i < n; ++i) {
        const double x = (i + 0.5) * grid.dx;
        const double rho = 1 + 0.2 * factor * std::sin(2*pi*x);
        grid.cells.push_back(to_conservative({rho, 1, 1}, 1.4));
    }
    return grid;
}

namespace {

constexpr std::size_t ghosts = 2;

struct LayerCell {
    ConservativeState q;
    PrimitiveState w;
};

} // namespace

RunStatistics evolve(Grid1D& grid, const GridScheme& scheme, const RiemannFluxSolver& solver,
                     double gamma, double cfl, double output_time, GridBoundary boundary,
                     const StepObserver& observer) {
    const std::size_t n = grid.cells.size();
    if (n == 0 || !std::isfinite(grid.dx) || grid.dx <= 0.0 || !std::isfinite(cfl)
        || cfl <= 0.0 || !std::isfinite(output_time) || output_time <= 0.0) {
        throw std::invalid_argument("grid size, cell width, CFL and output time must be positive and finite");
    }
    // В layer физические ячейки имеют индексы 2..N+1. В сетке и выходных данных — 0..N-1.
    std::vector<LayerCell> layer(n + 2 * ghosts);
    std::vector<CellEdges> edges(layer.size());
    std::vector<Flux> flux(n + 1);
    std::vector<ConservativeState> next(n);
    RunStatistics stats;
    std::size_t index = 0;
    const char* stage = "initial cell";
    try {
        while (stats.time < output_time) {
            double max_speed = 0.0;
            stage = "cell before step";
            for (index = 0; index < n; ++index) {
                const auto& q = grid.cells[index];
                const PrimitiveState w = to_primitive(q, gamma);
                layer[ghosts + index] = {q, w};
                const double speed = std::abs(w.u) + sound_speed(w, gamma);
                if (!std::isfinite(speed)) throw std::domain_error("non-finite signal speed");
                max_speed = std::max(max_speed, speed);
            }
            // На периоде сосед за правой границей — первая физическая ячейка.
            // Копируем оба слоя, чтобы и наклон у стыка имел полный шаблон.
            if (boundary == GridBoundary::Periodic) {
                for (std::size_t k = 0; k < ghosts; ++k) {
                    layer[ghosts - 1 - k] = layer[ghosts + n - 1 - k % n];
                    layer[ghosts + n + k] = layer[ghosts + k % n];
                }
            } else {
                std::fill_n(layer.begin(), ghosts, layer[ghosts]);
                std::fill_n(layer.end() - ghosts, ghosts, layer[ghosts + n - 1]);
            }

            const double remaining = output_time - stats.time;
            const double dt = std::min(cfl * (grid.dx / max_speed), remaining); // (15.24)
            if (!(dt > 0.0) || stats.time + dt == stats.time) {
                throw std::runtime_error("CFL step too small to advance time");
            }
            const double dt_over_dx = dt / grid.dx;

            // Обрабатываем также ближайшие фиктивные ячейки. Для их трёхточечного
            // шаблона как раз нужен второй фиктивный слой с каждой стороны.
            stage = "reconstruction (index includes two ghost cells)";
            for (index = ghosts - 1; index <= ghosts + n; ++index) {
                const CellStencil stencil{layer[index - 1].w, layer[index].w,
                                          layer[index + 1].w, layer[index].q};
                edges[index] = scheme.reconstruct(stencil, gamma, dt_over_dx, stats.replacements);
            }
            // Один поток на грань. Смежные ячейки используют одно и то же значение
            // с противоположными знаками, поэтому внутренние потоки сокращаются.
            stage = "face";
            for (index = 0; index <= n; ++index) {
                const std::size_t right = ghosts + index;
                flux[index] = solver.solve_flux(edges[right - 1].right, edges[right].left, gamma);
            }
            stage = "updated cell";
            for (index = 0; index < n; ++index) {
                next[index] = update_by_flux(grid.cells[index], flux[index], flux[index + 1], dt_over_dx);
                to_primitive(next[index], gamma); // Отрицательное давление обнаружится и на последнем шаге.
            }
            grid.cells.swap(next);
            ++stats.steps;
            stats.time = dt == remaining ? output_time : stats.time + dt;
            // Снимок видит только опубликованный слой. При ошибке очередного
            // шага сетка и статистика останутся на последнем успешном шаге.
            if (observer) observer(grid, stats);
        }
    } catch (const std::exception& error) {
        std::ostringstream message;
        message << "Calculation stopped at step " << stats.steps + 1 << ", t=" << std::setprecision(17)
                << stats.time << ", " << stage << ' ' << index
                << ", replacements=" << stats.replacements << ": " << error.what();
        throw EvolutionStopped(message.str(), stats);
    }
    return stats;
}
