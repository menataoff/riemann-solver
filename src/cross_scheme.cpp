#include "cross_scheme.hpp"
#include "euler.hpp"
#include "grid_physics.hpp"
#include "wave_function.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace {

bool positive(double value) {
    return value > 0.0 && std::isfinite(value);
}

double node_mass(const CrossCell& left, const CrossCell& right) {
    return 0.5 * left.mass + 0.5 * right.mass;
}

PrimitiveState cell_state(const CrossCell& cell, double width, double velocity, double gamma) {
    const double density = cell.mass / width;
    const double pressure = (gamma - 1.0) * cell.internal_energy * density;
    if (!positive(width) || !positive(cell.mass) || !positive(cell.internal_energy)
        || !positive(density) || !positive(pressure) || !std::isfinite(velocity)) {
        throw std::domain_error("nonpositive or non-finite cross cell state");
    }
    return {density, velocity, pressure};
}

struct CellLayer {
    double width;
    double density;
    double pressure;
    double sound;
    double total_pressure;
    double viscous_speed;
};

CellLayer cell_layer(const CrossGrid1D& grid, const std::vector<double>& half_velocity,
                     std::size_t cell, double gamma, const ArtificialViscosity& viscosity) {
    const double width = grid.nodes[cell + 1] - grid.nodes[cell];
    const auto w = cell_state(grid.cells[cell], width, 0.0, gamma);
    const double sound = sound_speed(w, gamma);
    const double compression = half_velocity[cell] - half_velocity[cell + 1];
    const auto q = viscous_pressure(viscosity, w.rho, sound, compression);
    const double total_pressure = w.p + q.pressure;
    if (!positive(sound) || !positive(total_pressure) || !std::isfinite(compression)) {
        throw std::domain_error("non-finite sound speed, pressure or velocity difference");
    }
    return {width, w.rho, w.p, sound, total_pressure, q.speed};
}

struct EdgeVelocity {
    double neighbor;
    double constant;

    double at(double interior_velocity) const { return neighbor * interior_velocity + constant; }
};

EdgeVelocity edge_velocity(const BoundaryCondition& boundary, const CellLayer& inside,
                           const CrossCell& cell, double old_velocity, double kick, bool left) {
    if (boundary.type == BoundaryType::Transmissive) return {0.0, old_velocity};

    if (boundary.field == BoundaryField::Velocity) {
        // Скорость расположена в узлах, поэтому соседний отсчёт на расстоянии dx.
        const auto weights = boundary_weights(boundary, inside.width);
        return {weights.inside, weights.target * boundary.target.u};
    }
    if (boundary.field != BoundaryField::Pressure) {
        throw std::invalid_argument("cross boundary requires a velocity or pressure condition");
    }
    const auto weights = boundary_weights(boundary, 0.5 * inside.width);
    const double external_pressure = weights.value(inside.pressure, boundary.target.p);
    if (!std::isfinite(external_pressure) || external_pressure < 0.0) {
        throw std::domain_error("cross boundary pressure must be finite and nonnegative");
    }
    // У крайнего узла половина массы ячейки. Внешнее давление действует внутрь области.
    const double direction = left ? 1.0 : -1.0;
    const double force = direction * (external_pressure - inside.total_pressure);
    return {0.0, old_velocity + kick * (force / (0.5 * cell.mass))};
}

void advance_velocity(std::vector<double>& next, const std::vector<double>& old,
                      const CrossGrid1D& grid, const std::vector<CellLayer>& layer,
                      const GridOptions& options, double kick, const char*& stage, std::size_t& index) {
    const std::size_t n = grid.cells.size();
    stage = "cross velocity at node";
    for (index = 1; index < n; ++index) {
        const double force = layer[index - 1].total_pressure - layer[index].total_pressure;
        next[index] = old[index] + kick * (force / node_mass(grid.cells[index - 1], grid.cells[index]));
    }
    if (options.left.type == BoundaryType::Periodic) {
        const double force = layer.back().total_pressure - layer.front().total_pressure;
        next.front() = next.back() = old.front() + kick * (force / node_mass(grid.cells.back(), grid.cells.front()));
    } else {
        stage = "left cross boundary at node";
        index = 0;
        const auto left = edge_velocity(options.left, layer.front(), grid.cells.front(), old.front(), kick, true);
        stage = "right cross boundary at node";
        index = n;
        const auto right = edge_velocity(options.right, layer.back(), grid.cells.back(), old.back(), kick, false);
        if (n > 1) {
            next.front() = left.at(next[1]);
            next.back() = right.at(next[n - 1]);
        } else {
            // При одной ячейке сосед каждого узла сам находится на границе.
            stage = "cross conditions on a single cell, node";
            const double product = right.neighbor * left.neighbor;
            const double determinant = 1.0 - product;
            const double rhs = right.at(left.constant);
            if (!std::isfinite(product) || !std::isfinite(rhs)) {
                throw std::domain_error("non-finite velocity conditions on a single cell");
            }
            const double tolerance = 8.0 * std::numeric_limits<double>::epsilon();
            if (std::abs(determinant) <= tolerance * std::max(1.0, std::abs(product))) {
                const double scale = std::abs(right.constant) + std::abs(right.neighbor * left.constant);
                if (std::abs(rhs) > tolerance * scale) {
                    throw std::invalid_argument("incompatible velocity conditions on a single cell");
                }
                // Из совместных пар выбираем ближайшую к прежним скоростям.
                next.back() = (old.back() + left.neighbor * (old.front() - left.constant))
                            / (1.0 + left.neighbor * left.neighbor);
            } else {
                next.back() = rhs / determinant;
            }
            next.front() = left.at(next.back());
        }
    }
    stage = "cross velocity at node";
    for (index = 0; index <= n; ++index) {
        if (!std::isfinite(next[index])) throw std::domain_error("non-finite node velocity");
    }
}

} // namespace

CrossGrid1D make_cross_grid(const Grid1D& initial, double gamma) {
    const std::size_t n = initial.cells.size();
    if (n == 0) throw std::invalid_argument("cross requires at least one cell");

    CrossGrid1D grid;
    grid.nodes.resize(n + 1);
    grid.velocity.resize(n + 1);
    grid.cells.reserve(n);
    std::vector<double> cell_velocity(n);
    for (std::size_t i = 0; i <= n; ++i) grid.nodes[i] = initial.face_x(i);
    for (std::size_t i = 0; i < n; ++i) {
        const auto w = to_primitive(initial.cells[i], gamma);
        const double width = grid.nodes[i + 1] - grid.nodes[i];
        const CrossCell cell{w.rho * width, w.p / ((gamma - 1.0) * w.rho)};
        cell_state(cell, width, w.u, gamma);
        grid.cells.push_back(cell);
        cell_velocity[i] = w.u;
    }
    grid.velocity.front() = cell_velocity.front();
    grid.velocity.back() = cell_velocity.back();
    for (std::size_t i = 1; i < n; ++i) {
        const double mass = node_mass(grid.cells[i - 1], grid.cells[i]);
        grid.velocity[i] = (0.5 * grid.cells[i - 1].mass / mass) * cell_velocity[i - 1]
                         + (0.5 * grid.cells[i].mass / mass) * cell_velocity[i];
    }
    return grid;
}

RunStatistics evolve_cross(CrossGrid1D& grid, double gamma, double cfl, double output_time,
                           const GridOptions& options) {
    const std::size_t n = grid.cells.size();
    if (n == 0 || grid.nodes.size() != n + 1 || grid.velocity.size() != n + 1
        || !std::isfinite(gamma) || gamma <= 1.0 || !positive(cfl) || cfl > 1.0 || !positive(output_time)) {
        throw std::invalid_argument("cross needs a valid grid, gamma > 1, 0 < CFL <= 1 and positive output time");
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

    const double period = grid.nodes.back() - grid.nodes.front();
    std::vector<double> half_velocity = grid.velocity;
    std::vector<double> next_half(n + 1);
    std::vector<CellLayer> layer(n), next_layer(n);
    CrossGrid1D next = grid;
    RunStatistics stats;
    double previous_step = 0.0;
    const char* stage = "initial cross cell";
    std::size_t index = 0;
    try {
        if (periodic && half_velocity.front() != half_velocity.back()) {
            const double left_weight = 0.5 * grid.cells.front().mass / node_mass(grid.cells.front(), grid.cells.back());
            half_velocity.front() = half_velocity.back()
                = left_weight * half_velocity.front() + (1.0 - left_weight) * half_velocity.back();
        }
        for (index = 0; index < n; ++index) layer[index] = cell_layer(grid, half_velocity, index, gamma, viscosity);
        advance_velocity(next_half, half_velocity, grid, layer, options, 0.0, stage, index);
        half_velocity.swap(next_half);

        stage = "initial cross cell";
        for (index = 0; index < n; ++index) layer[index] = cell_layer(grid, half_velocity, index, gamma, viscosity);
        while (stats.time < output_time) {
            const double remaining = output_time - stats.time;
            double dt = remaining;
            stage = "cross time step at cell";
            for (index = 0; index < n; ++index) {
                const auto& cell = layer[index];
                const double speed = cell.sound + 2.0 * cell.viscous_speed;
                if (!positive(speed)) throw std::domain_error("non-finite cross CFL speed");
                dt = std::min(dt, cfl * (cell.width / speed));
                const double compression = half_velocity[index] - half_velocity[index + 1];
                if (compression > 0.0) dt = std::min(dt, 0.5 * cell.width / compression);
            }
            for (int attempt = 0; ; ++attempt) {
                if (!positive(dt) || stats.time + dt == stats.time) {
                    throw std::runtime_error("cross time step too small to advance time");
                }
                try {
                    // При переменном шаге расстояние между соседними полуслоями равно (dt_old + dt)/2.
                    const double kick = 0.5 * previous_step + 0.5 * dt;
                    advance_velocity(next_half, half_velocity, grid, layer, options, kick, stage, index);
                    for (index = 0; index <= n; ++index) {
                        next.nodes[index] = grid.nodes[index] + dt * next_half[index];
                    }
                    if (periodic) next.nodes.back() = next.nodes.front() + period;

                    stage = "cross update at cell";
                    for (index = 0; index < n; ++index) {
                        const auto& old = layer[index];
                        const auto& cell = grid.cells[index];
                        const double width = next.nodes[index + 1] - next.nodes[index];
                        if (!positive(width)) throw std::domain_error("cross cell collapsed or nodes crossed");
                        const double volume = width / cell.mass;
                        const double delta_volume = (width - old.width) / cell.mass;
                        const double denominator = 1.0 + 0.5 * (gamma - 1.0) * delta_volume / volume;
                        if (!positive(denominator)) throw std::domain_error("invalid cross energy denominator");

                        // (13.7) с работой вязкости от сжатия на полуслое перемещения.
                        const double compression = next_half[index] - next_half[index + 1];
                        const auto q = viscous_pressure(viscosity, old.density, old.sound, compression);
                        next.cells[index].internal_energy = (cell.internal_energy
                            - (0.5 * old.pressure + q.pressure) * delta_volume) / denominator;
                        next_layer[index] = cell_layer(next, next_half, index, gamma, viscosity);
                    }
                    // Скорости для профиля синхронизируем с новым целым слоем.
                    advance_velocity(next.velocity, next_half, next, next_layer, options, 0.5 * dt, stage, index);
                    break;
                } catch (const std::domain_error&) {
                    if (attempt == 30) throw;
                    dt *= 0.5;
                }
            }
            std::swap(grid, next);
            layer.swap(next_layer);
            half_velocity.swap(next_half);
            previous_step = dt;
            ++stats.steps;
            stats.time = dt == remaining ? output_time : stats.time + dt;
        }
    } catch (const std::exception& error) {
        std::ostringstream message;
        message << "Calculation stopped at cross step " << stats.steps + 1 << ", t=" << std::setprecision(17)
                << stats.time << ", " << stage << ' ' << index << ": " << error.what();
        throw EvolutionStopped(message.str(), stats);
    }
    return stats;
}

Grid1D cross_profile(const CrossGrid1D& grid, double gamma) {
    const std::size_t n = grid.cells.size();
    Grid1D profile{grid.nodes.front(), (grid.nodes.back() - grid.nodes.front()) / n, {}, grid.nodes};
    profile.cells.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double u = 0.5 * grid.velocity[i] + 0.5 * grid.velocity[i + 1];
        profile.cells.push_back(to_conservative(cell_state(grid.cells[i], profile.cell_width(i), u, gamma), gamma));
    }
    return profile;
}
