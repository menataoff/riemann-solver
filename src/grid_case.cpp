#include "grid_case.hpp"
#include "cross_scheme.hpp"
#include "density_error.hpp"
#include "euler.hpp"
#include "output.hpp"
#include "solver_factory.hpp"

#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>

namespace {

const char* boundary_name(BoundaryType type) {
    switch (type) {
        case BoundaryType::Transmissive: return "transmissive";
        case BoundaryType::Dirichlet: return "dirichlet";
        case BoundaryType::Neumann: return "neumann";
        case BoundaryType::Robin: return "robin";
        case BoundaryType::Periodic: return "periodic";
    }
    throw std::invalid_argument("unknown boundary type");
}

} // namespace

void run_grid_case(const Config& config) {
    auto grid = make_riemann_grid(config.cell_count, config.x_min, config.x_max, config.discontinuity,
                                  config.left, config.right, config.gamma);
    const GridOptions options{config.left_boundary, config.right_boundary, config.viscosity};
    std::optional<CrossGrid1D> cross;
    RunStatistics run;
    if (config.scheme_name == "cross") {
        cross = make_cross_grid(grid, config.gamma);
        run = evolve_cross(*cross, config.gamma, config.cfl, config.sample_time, options);
        grid = cross_profile(*cross, config.gamma);
    } else {
        const auto scheme = make_scheme(config.scheme_name);
        const auto solver = make_solver(config.solver_name);
        run = evolve(grid, *scheme, *solver, config.gamma, config.cfl, config.sample_time, options);
    }
    std::optional<DensityComparison> reference;
    const bool reference_boundaries = cross
        ? options.left.type == BoundaryType::Transmissive && options.right.type == BoundaryType::Transmissive
        : options.left.copies_interior() && options.right.copies_interior();
    if (!options.viscosity.active() && reference_boundaries) {
        reference = compare_density(grid, config.left, config.right, config.gamma, config.discontinuity, run.time);
    }

    // Две строки комментариев сохраняют параметры и диагностику вместе с профилем.
    // Дальше идёт обычная таблица CSV, одна строка на физическую ячейку.
    std::ostringstream summary;
    summary << std::setprecision(17) << "# scheme=" << config.scheme_name << " N=" << grid.cells.size()
            << " CFL=" << config.cfl << " t=" << run.time << " steps=" << run.steps;
    if (options.left.type != BoundaryType::Transmissive || options.right.type != BoundaryType::Transmissive) {
        summary << " boundary_left=" << boundary_name(options.left.type)
                << " boundary_right=" << boundary_name(options.right.type);
    }
    if (options.viscosity.enabled) {
        summary << " viscosity=" << (options.viscosity.active() ? "artificial" : "off")
                << " linear=" << options.viscosity.linear << " quadratic=" << options.viscosity.quadratic;
    }
    if (cross) summary << " mesh=lagrangian";
    if (reference) {
        summary << "\n# density_L1=" << reference->l1_error << " TV=" << reference->tv_numerical
                << " TV_exact=" << reference->tv_exact << " TV_excess=" << reference->tv_excess();
    } else {
        summary << "\n# exact_reference=unavailable TV=" << density_total_variation(grid);
    }
    summary << " replacements=" << run.replacements << '\n';
    Output output(config);
    auto& out = output.get_stream();
    out << summary.str() << "x,rho,u,p,e,rho_exact_avg";
    if (cross) out << ",x_left,x_right,cell_mass,u_left,u_right";
    out << '\n' << std::setprecision(17);
    for (std::size_t i = 0; i < grid.cells.size(); ++i) {
        const PrimitiveState w = to_primitive(grid.cells[i], config.gamma);
        const double x = grid.face_x(i) + 0.5 * grid.cell_width(i);
        const double e = w.p / ((config.gamma - 1.0) * w.rho);
        out << x << ',' << w.rho << ',' << w.u << ',' << w.p << ',' << e << ',';
        if (reference) out << reference->exact_averages[i];
        if (cross) {
            out << ',' << cross->nodes[i] << ',' << cross->nodes[i + 1] << ',' << cross->cells[i].mass
                << ',' << cross->velocity[i] << ',' << cross->velocity[i + 1];
        }
        out << '\n';
    }
    out.flush();
    if (!out) throw std::runtime_error("Cannot write grid output");
    if (config.output_destination == "file") {
        std::cout << summary.str() << "Profile: " << config.output_file << '\n';
    }
}
