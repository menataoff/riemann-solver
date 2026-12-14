#include "finite_volume.hpp"
#include "euler.hpp"
#include "grid_physics.hpp"
#include "wave_function.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <optional>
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

PrimitiveState boundary_state(const BoundaryCondition& condition, const PrimitiveState& inside,
                              double half_dx) {
    const auto weights = boundary_weights(condition, half_dx);
    return {weights.value(inside.rho, condition.target.rho),
            weights.value(inside.u, condition.target.u),
            weights.value(inside.p, condition.target.p)};
}

std::optional<PrimitiveState> fill_boundary(std::vector<LayerCell>& layer, bool left,
                                            const BoundaryCondition& condition, double dx, double gamma) {
    const auto first_ghost = left ? layer.begin() : layer.end() - ghosts;
    const auto& inside = left ? layer[ghosts] : layer[layer.size() - ghosts - 1];
    if (condition.copies_interior()) {
        std::fill_n(first_ghost, ghosts, inside);
        return std::nullopt;
    }
    const auto w = boundary_state(condition, inside.w, 0.5 * dx);
    // Продолжение значения с грани в фиктивные ячейки даёт шаблон для minmod.
    std::fill_n(first_ghost, ghosts, LayerCell{to_conservative(w, gamma), w});
    return w;
}

struct ViscousFlux {
    double pressure = 0.0;
    double work = 0.0;
    double speed = 0.0;
};

ViscousFlux artificial_viscosity_flux(const PrimitiveState& left, const PrimitiveState& right,
                                     const PrimitiveState* boundary, double gamma,
                                     const ArtificialViscosity& viscosity) {
    // На краю расстояние от центра ячейки до грани равно dx/2.
    const double inverse_spacing = boundary ? 2.0 : 1.0;
    const double compression = (left.u - right.u) * inverse_spacing;
    if (compression <= 0.0) return {};

    const PrimitiveState average{0.5 * left.rho + 0.5 * right.rho,
                                 0.5 * left.u   + 0.5 * right.u,
                                 0.5 * left.p   + 0.5 * right.p};
    const auto& w = boundary ? *boundary : average;
    const auto q = viscous_pressure(viscosity, w.rho, sound_speed(w, gamma), compression);
    const double work = q.pressure * w.u;
    // Производная q по скачку скорости задаёт оценку явного шага для вязкости.
    const double speed = inverse_spacing * q.speed * (w.rho / std::min(left.rho, right.rho));
    if (!std::isfinite(work) || !std::isfinite(speed)) {
        throw std::domain_error("non-finite artificial viscosity flux");
    }
    return {q.pressure, work, speed};
}

} // namespace

RunStatistics evolve(Grid1D& grid, const GridScheme& scheme, const RiemannFluxSolver& solver,
                     double gamma, double cfl, double output_time, GridBoundary boundary,
                     const StepObserver& observer) {
    GridOptions options;
    if (boundary == GridBoundary::Periodic) {
        options.left.type = options.right.type = BoundaryType::Periodic;
    }
    return evolve(grid, scheme, solver, gamma, cfl, output_time, options, observer);
}

RunStatistics evolve(Grid1D& grid, const GridScheme& scheme, const RiemannFluxSolver& solver,
                     double gamma, double cfl, double output_time, const GridOptions& options,
                     const StepObserver& observer) {
    if (!grid.faces.empty()) throw std::invalid_argument("Eulerian schemes require a uniform grid");
    const std::size_t n = grid.cells.size();
    if (n == 0 || !std::isfinite(grid.dx) || grid.dx <= 0.0 || !std::isfinite(cfl)
        || cfl <= 0.0 || !std::isfinite(output_time) || output_time <= 0.0) {
        throw std::invalid_argument("grid size, cell width, CFL and output time must be positive and finite");
    }
    const bool periodic = options.left.type == BoundaryType::Periodic;
    if (periodic != (options.right.type == BoundaryType::Periodic)) {
        throw std::invalid_argument("periodic boundary conditions must be set on both sides");
    }
    const auto& viscosity = options.viscosity;
    if (!std::isfinite(viscosity.linear) || !std::isfinite(viscosity.quadratic)
        || viscosity.linear < 0.0 || viscosity.quadratic < 0.0) {
        throw std::invalid_argument("viscosity coefficients must be finite and nonnegative");
    }
    const bool viscous = viscosity.active();
    // В layer физические ячейки имеют индексы 2..N+1. В сетке и выходных данных — 0..N-1.
    std::vector<LayerCell> layer(n + 2 * ghosts);
    std::vector<CellEdges> edges(layer.size());
    std::vector<Flux> flux(n + 1);
    std::vector<ViscousFlux> viscosity_flux(viscous ? n + 1 : 0);
    std::vector<ConservativeState> next(n);
    RunStatistics stats;
    std::size_t index = 0;
    const char* stage = "initial cell";
    try {
        while (stats.time < output_time) {
            double max_speed = 0.0;
            const auto update_max_speed = [&](const PrimitiveState& w) {
                const double speed = std::abs(w.u) + sound_speed(w, gamma);
                if (!std::isfinite(speed)) throw std::domain_error("non-finite signal speed");
                max_speed = std::max(max_speed, speed);
            };
            stage = "cell before step";
            for (index = 0; index < n; ++index) {
                const auto& q = grid.cells[index];
                const PrimitiveState w = to_primitive(q, gamma);
                layer[ghosts + index] = {q, w};
                update_max_speed(w);
            }
            // На периоде сосед за правой границей — первая физическая ячейка.
            // Копируем оба слоя, чтобы и наклон у стыка имел полный шаблон.
            std::optional<PrimitiveState> left_face, right_face;
            if (periodic) {
                for (std::size_t k = 0; k < ghosts; ++k) {
                    layer[ghosts - 1 - k] = layer[ghosts + n - 1 - k % n];
                    layer[ghosts + n + k] = layer[ghosts + k % n];
                }
            } else {
                stage = "left boundary face";
                index = 0;
                left_face = fill_boundary(layer, true, options.left, grid.dx, gamma);
                if (left_face) update_max_speed(*left_face);
                stage = "right boundary face";
                index = n;
                right_face = fill_boundary(layer, false, options.right, grid.dx, gamma);
                if (right_face) update_max_speed(*right_face);
            }
            const auto prescribed_face = [&](std::size_t face) -> const PrimitiveState* {
                if (face == 0 && left_face) return &*left_face;
                if (face == n && right_face) return &*right_face;
                return nullptr;
            };

            if (viscous) {
                double max_viscous_speed = 0.0;
                stage = "viscosity at face";
                for (index = 0; index <= n; ++index) {
                    const std::size_t right = ghosts + index;
                    viscosity_flux[index] = artificial_viscosity_flux(layer[right - 1].w, layer[right].w,
                                                                     prescribed_face(index), gamma, viscosity);
                    max_viscous_speed = std::max(max_viscous_speed, viscosity_flux[index].speed);
                }
                // Явная диффузия даёт вклад с двух граней ячейки.
                max_speed += 2.0 * max_viscous_speed;
                if (!std::isfinite(max_speed)) throw std::domain_error("non-finite combined signal speed");
            }

            const double remaining = output_time - stats.time;
            stage = "time step after face";
            index = n;
            const double dt = std::min(cfl * (grid.dx / max_speed), remaining); // (15.24)
            if (!(dt > 0.0) || stats.time + dt == stats.time) {
                throw std::runtime_error("CFL step too small to advance time");
            }
            const double dt_over_dx = dt / grid.dx;

            // Если поток на границе берётся из задачи Римана, реконструируем и
            // ближайшую фиктивную ячейку. На грани с заданным W используем его напрямую.
            stage = "reconstruction (index includes two ghost cells)";
            const auto first = left_face ? ghosts : ghosts - 1;
            const auto last = right_face ? ghosts + n - 1 : ghosts + n;
            for (index = first; index <= last; ++index) {
                const CellStencil stencil{layer[index - 1].w, layer[index].w,
                                          layer[index + 1].w, layer[index].q};
                edges[index] = scheme.reconstruct(stencil, gamma, dt_over_dx, stats.replacements);
            }
            // Один поток на грань. Смежные ячейки используют одно и то же значение
            // с противоположными знаками, поэтому внутренние потоки сокращаются.
            stage = "face";
            for (index = 0; index <= n; ++index) {
                const std::size_t right = ghosts + index;
                const auto* prescribed = prescribed_face(index);
                flux[index] = prescribed ? euler_flux(*prescribed, gamma)
                                         : solver.solve_flux(edges[right - 1].right, edges[right].left, gamma);
                if (viscous) {
                    flux[index].momentum += viscosity_flux[index].pressure;
                    flux[index].energy += viscosity_flux[index].work;
                }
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
