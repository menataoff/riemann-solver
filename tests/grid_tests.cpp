#include "config.hpp"
#include "density_error.hpp"
#include "euler.hpp"
#include "finite_volume.hpp"
#include "solver_factory.hpp"
#include "toro_cases.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

constexpr double gamma_gas = 1.4;

void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

void near(double value, double expected, const std::string& label) {
    require(std::abs(value - expected) < 1e-12, label);
}

void check_constant(const GridScheme& scheme, const RiemannFluxSolver& solver) {
    const PrimitiveState w{1.25, -0.5, 0.8};
    Grid1D grid = make_riemann_grid(1, 0, 1, 0.4, w, w, gamma_gas);
    const auto run = evolve(grid, scheme, solver, gamma_gas, 0.4, 0.7);
    require(run.time == 0.7 && run.steps == 3 && run.replacements == 0, "CFL and last step");
    const auto final = to_primitive(grid.cells.front(), gamma_gas);
    near(final.rho, w.rho, "constant density");
    near(final.u, w.u, "constant velocity");
    near(final.p, w.p, "constant pressure");
}

void check_godunov_step(const GridScheme& scheme, const RiemannFluxSolver& solver) {
    const PrimitiveState left{1, 0, 1}, right{0.125, 0, 0.1};
    auto grid = make_riemann_grid(2, 0, 1, 0.5, left, right, gamma_gas);
    const double dt = 0.01;
    const auto stats = evolve(grid, scheme, solver, gamma_gas, 0.45, dt);
    require(stats.steps == 1, "one short step");
    // У границ газ покоится: поток массы нулевой, поток импульса равен p.
    const Flux middle = solver.solve_flux(left, right, gamma_gas);
    near(grid.cells[0].rho, left.rho - dt / grid.dx * middle.mass, "left cell flux sign");
    near(grid.cells[1].rho, right.rho + dt / grid.dx * middle.mass, "right cell flux sign");
    near(grid.cells[0].momentum + grid.cells[1].momentum,
         dt / grid.dx * (left.p - right.p), "momentum balance");
    near(grid.cells[0].energy + grid.cells[1].energy,
         (left.p + right.p) / (gamma_gas - 1), "energy balance");
}

void check_observer(const GridScheme& scheme, const RiemannFluxSolver& solver) {
    const PrimitiveState left{1, 0, 1}, right{0.125, 0, 0.1};
    auto watched = make_riemann_grid(8, 0, 1, 0.5, left, right, gamma_gas);
    auto plain = watched;
    std::size_t calls = 0;
    double previous_time = 0.0;
    const auto run = evolve(watched, scheme, solver, gamma_gas, 0.45, 0.1,
                            GridBoundary::Transmissive,
                            [&](const Grid1D& snapshot, const RunStatistics& stats) {
                                ++calls;
                                require(stats.steps == calls && stats.time > previous_time,
                                        "observer must see accepted steps in order");
                                require(snapshot.cells.size() == watched.cells.size(),
                                        "observer must see the whole grid");
                                previous_time = stats.time;
                            });
    const auto baseline = evolve(plain, scheme, solver, gamma_gas, 0.45, 0.1);
    require(calls == run.steps && run.time == baseline.time, "observer final statistics");
    for (std::size_t i = 0; i < watched.cells.size(); ++i) {
        near(watched.cells[i].rho, plain.cells[i].rho, "observer changes the solution");
    }
}

void check_cut_cell() {
    const PrimitiveState left{2, 1, 1}, right{1, -2, 0.4};
    auto grid = make_riemann_grid(2, 0, 1, 0.125, left, right, gamma_gas);
    near(grid.cells[0].rho, 1.25, "cut-cell density");
    near(grid.cells[0].momentum, -1, "cut-cell momentum");
    near(grid.cells[0].energy, 0.25 * 3.5 + 0.75 * 3, "cut-cell total energy");
}

void check_periodic_contact(const GridScheme& scheme, const RiemannFluxSolver& solver) {
    // При одинаковых u = p = 1 поток переносит плотность слева направо.
    // За один короткий шаг в первую ячейку входит газ из четвёртой.
    auto grid = make_riemann_grid(4, 0, 1, 0.5, {1, 1, 1}, {2, 1, 1}, gamma_gas);
    evolve(grid, scheme, solver, gamma_gas, 0.45, 0.01, GridBoundary::Periodic);
    near(grid.cells.front().rho, 1.04, "periodic inflow");
    near(grid.cells[2].rho, 1.96, "periodic internal contact");
}

void check_kolgan(const RiemannFluxSolver& solver) {
    const auto scheme = make_scheme("gk");
    check_constant(*scheme, solver);
    // Плотность растёт, скорость имеет максимум, давление убывает.
    // Эти три компоненты проверяют все ветви minmod на одном шаблоне.
    const PrimitiveState left{1, 1, 3}, center{2, 3, 2}, right{5, 2, 1.5};
    const auto q = to_conservative(center, gamma_gas);
    std::size_t replacements = 0;
    const auto edges = scheme->reconstruct({left, center, right, q}, gamma_gas, 0.1, replacements);
    near(edges.left.rho, 1.5, "limited density at left edge");
    near(edges.right.rho, 2.5, "limited density at right edge");
    near(edges.left.u, 3, "velocity maximum at left edge");
    near(edges.right.u, 3, "velocity maximum at right edge");
    near(edges.left.p, 2.25, "decreasing pressure at left edge");
    near(edges.right.p, 1.75, "decreasing pressure at right edge");
    require(replacements == 0, "positive reconstruction needs no replacement");
}

void check_rodionov(const RiemannFluxSolver& solver) {
    const auto scheme = make_scheme("gkr");
    check_constant(*scheme, solver);
    const PrimitiveState left{1, 0, 1}, center{1, 1, 1}, right{1, 2, 1};
    const auto q = to_conservative(center, gamma_gas);
    std::size_t replacements = 0;
    const auto edges = scheme->reconstruct({left, center, right, q}, gamma_gas, 0.2, replacements);
    // Вручную: Fсправа - Fслева = (1, 2, 5.125), Qпр = (0.8, 0.6, 1.975).
    // Wпр = (0.8, 0.75, 0.7), откуда Wполушага = (0.9, 0.875, 0.85).
    near(edges.left.rho, 0.9, "predicted density");
    near(edges.right.rho, 0.9, "predicted density on right");
    near(edges.left.p, 0.85, "primitive pressure average");
    near(edges.right.p, 0.85, "primitive pressure average on right");
    near(edges.left.u, 0.375, "left velocity at half step");
    near(edges.right.u, 1.375, "right velocity at half step");
    require(replacements == 0, "valid predictor");
}

void check_density_comparison() {
    // Контакт переходит из x=0.25 в x=0.32. Вторая ячейка на 28% занята
    // левым газом: её точное среднее 1.72, хотя в центре плотность равна 2.
    const PrimitiveState left{1, 1, 1}, right{2, 1, 1};
    auto grid = make_riemann_grid(4, 0, 1, 0.25, left, right, gamma_gas);
    const double values[] = {1.1, 1.5, 1.9, 1.9};
    for (std::size_t i = 0; i < grid.cells.size(); ++i) {
        grid.cells[i] = to_conservative({values[i], 1, 1}, gamma_gas);
    }
    const auto comparison = compare_density(grid, left, right, gamma_gas, 0.25, 0.07);
    near(comparison.exact_averages[1], 1.72, "reference density across a moving contact");
    near(comparison.l1_error, 0.13, "cell-average L1 error");
    near(comparison.tv_exact, 1.0, "total variation of reference averages");
    near(comparison.tv_excess(), -0.2, "signed excess variation");
}

void check_replacement() {
    // У minmod положительные средние обычно дают положительные грани.
    // Здесь разность 1 - 1e-20 округляется до 1. При быстром переносе
    // предсказанная плотность ещё положительна, а вычитание на левой грани даёт ровно 0.
    const PrimitiveState left{1e-20, 1, 1}, center{1, 1, 1}, right{2, 1, 1};
    const auto q = to_conservative(center, gamma_gas);
    std::size_t replacements = 0;
    const auto scheme = make_scheme("gkr");
    const auto edges = scheme->reconstruct({left, center, right, q}, gamma_gas,
                                           std::nextafter(1.0, 0.0), replacements);
    require(replacements == 1, "one invalid side must count as one replacement");
    near(edges.left.rho, center.rho, "first-order replacement density");
    near(edges.left.u, center.u, "first-order replacement velocity");
    near(edges.left.p, center.p, "first-order replacement pressure");
}

void check_breakdown(const GridScheme& scheme, const RiemannFluxSolver& solver) {
    auto grid = make_riemann_grid(2, 0, 1, 0.5, {0.125, 0, 0.1}, {1, 0, 1}, gamma_gas);
    const auto initial = grid.cells;
    std::string message;
    try {
        evolve(grid, scheme, solver, gamma_gas, 10.0, 1.5);
    } catch (const EvolutionStopped& error) {
        message = error.what();
        require(error.statistics.time == 0.0 && error.statistics.steps == 0
                && error.statistics.replacements == 0, "failed first step must keep its diagnostics");
    }
    // Неудача во второй ячейке должна отменить и уже вычисленное обновление первой.
    require(message.find("updated cell 1") != std::string::npos, "negative density must stop the step");
    for (std::size_t i = 0; i < grid.cells.size(); ++i) {
        require(grid.cells[i].rho == initial[i].rho && grid.cells[i].momentum == initial[i].momentum
                && grid.cells[i].energy == initial[i].energy, "partial step was published");
    }

    grid.cells[0].energy = std::numeric_limits<double>::quiet_NaN();
    message.clear();
    try {
        evolve(grid, scheme, solver, gamma_gas, 0.45, 0.01);
    } catch (const std::runtime_error& error) {
        message = error.what();
    }
    require(message.find("cell before step 0") != std::string::npos, "non-finite cell must stop the run");
}

void check_toro_profiles(const RiemannFluxSolver& solver) {
    // Эти контрольные числа для Сода различают выбор стороны на грани и слоя по времени.
    // Проверки на одном постоянном состоянии таких ошибок не видят.
    struct Method { const char* name; double sod_l1; };
    const Method methods[] = {{"godunov", 0.01133181}, {"gk", 0.00204265}, {"gkr", 0.00324708}};
    for (const auto& test : toro_cases()) {
        const Config config = load_config(test.config_file);
        for (const auto& method : methods) {
            const auto scheme = make_scheme(method.name);
            auto grid = make_riemann_grid(200, config.x_min, config.x_max, config.discontinuity,
                                          config.left, config.right, config.gamma);
            const auto run = evolve(grid, *scheme, solver, config.gamma, 0.45, config.sample_time);
            const auto density = compare_density(grid, config.left, config.right, config.gamma,
                                                 config.discontinuity, run.time);
            std::cout << "Toro " << test.number << " " << method.name << " steps=" << run.steps
                      << " density_L1=" << density.l1_error << " TV_excess=" << density.tv_excess()
                      << " replacements=" << run.replacements << '\n';
            require(run.time == config.sample_time && run.replacements == 0, "Toro time or replacements");
            require(std::isfinite(density.l1_error) && std::isfinite(density.tv_excess()), "Toro metrics");
            if (test.number == 1) {
                require(std::abs(density.l1_error - method.sod_l1) < 1e-7, "Sod grid error");
            }
        }
    }
}

} // namespace

int main() {
    try {
        const auto solver = make_solver("exact");
        const auto scheme = make_scheme("godunov");
        check_constant(*scheme, *solver);
        check_godunov_step(*scheme, *solver);
        check_observer(*scheme, *solver);
        check_cut_cell();
        check_periodic_contact(*scheme, *solver);
        check_kolgan(*solver);
        check_rodionov(*solver);
        check_density_comparison();
        check_replacement();
        check_breakdown(*scheme, *solver);
        check_toro_profiles(*solver);
        std::cout << "Grid checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
