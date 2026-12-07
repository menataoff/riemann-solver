#include "grid_case.hpp"
#include "density_error.hpp"
#include "euler.hpp"
#include "output.hpp"
#include "solver_factory.hpp"

#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

void run_grid_case(const Config& config) {
    const auto scheme = make_scheme(config.scheme_name);
    const auto solver = make_solver(config.solver_name);
    auto grid = make_riemann_grid(config.cell_count, config.x_min, config.x_max, config.discontinuity,
                                  config.left, config.right, config.gamma);
    const auto run = evolve(grid, *scheme, *solver, config.gamma, config.cfl, config.sample_time);
    const auto density = compare_density(grid, config.left, config.right, config.gamma,
                                         config.discontinuity, run.time);

    // Две строки комментариев сохраняют параметры и диагностику вместе с профилем.
    // Дальше идёт обычная таблица CSV, одна строка на физическую ячейку.
    std::ostringstream summary;
    summary << std::setprecision(17) << "# scheme=" << config.scheme_name << " N=" << grid.cells.size()
            << " CFL=" << config.cfl << " t=" << run.time << " steps=" << run.steps << '\n'
            << "# density_L1=" << density.l1_error << " TV=" << density.tv_numerical
            << " TV_exact=" << density.tv_exact << " TV_excess=" << density.tv_excess()
            << " replacements=" << run.replacements << '\n';
    Output output(config);
    auto& out = output.get_stream();
    out << summary.str() << "x,rho,u,p,e,rho_exact_avg\n" << std::setprecision(17);
    for (std::size_t i = 0; i < grid.cells.size(); ++i) {
        const PrimitiveState w = to_primitive(grid.cells[i], config.gamma);
        const double x = grid.face_x(i) + 0.5 * grid.dx;
        const double e = w.p / ((config.gamma - 1.0) * w.rho);
        out << x << ',' << w.rho << ',' << w.u << ',' << w.p << ',' << e << ','
            << density.exact_averages[i] << '\n';
    }
    out.flush();
    if (!out) throw std::runtime_error("Cannot write grid output");
    if (config.output_destination == "file") {
        std::cout << summary.str() << "Profile: " << config.output_file << '\n';
    }
}
