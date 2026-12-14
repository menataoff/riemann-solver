#include "artifact_metrics.hpp"
#include "config.hpp"
#include "density_error.hpp"
#include "euler.hpp"
#include "finite_volume.hpp"
#include "sample_solution.hpp"
#include "solver_factory.hpp"
#include "toro_cases.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Experiment {
    const char* artifact;
    const char* variant;
    int test; // Ноль означает гладкую периодическую энтропийную волну.
    const char* scheme;
    int cells;
    double cfl;
    double shift_cells; // Сдвиг x0 в долях ширины ячейки.
};

// Внутри каждой группы меняется один фактор относительно строки base.
// Повторное название варианта допустимо в другой группе: ключ — пара
// artifact, variant. ГК и ГКР здесь не модифицируются.
const std::vector<Experiment> experiments{
    {"sod_star", "base", 1, "gk", 200, 0.45, 0},
    {"sod_star", "godunov", 1, "godunov", 200, 0.45, 0},
    {"sod_star", "gkr", 1, "gkr", 200, 0.45, 0},
    {"sod_star", "lower_cfl", 1, "gk", 200, 0.3, 0},
    {"sod_star", "shift", 1, "gk", 200, 0.45, 0.5},

    {"low_pressure", "base", 2, "godunov", 200, 0.45, 0},
    {"low_pressure", "gk", 2, "gk", 200, 0.45, 0},
    {"low_pressure", "gkr", 2, "gkr", 200, 0.45, 0},
    {"low_pressure", "refine", 2, "godunov", 800, 0.45, 0},
    {"low_pressure", "gkr_refine", 2, "gkr", 800, 0.45, 0},
    {"low_pressure", "higher_cfl", 2, "godunov", 200, 0.9, 0},

    {"fan_step", "base", 2, "godunov", 400, 1.1, 0},
    {"fan_step", "lower_cfl", 2, "godunov", 400, 1.0, 0},
    {"fan_step", "gkr", 2, "gkr", 400, 1.1, 0},
    {"fan_step", "gkr_lower_cfl", 2, "gkr", 400, 1.0, 0},

    {"tail_3", "base", 3, "gk", 200, 0.45, 0},
    {"tail_3", "godunov", 3, "godunov", 200, 0.45, 0},
    {"tail_3", "gkr", 3, "gkr", 200, 0.45, 0},
    {"tail_3", "lower_cfl", 3, "gk", 200, 0.3, 0},
    {"tail_3", "refine", 3, "gk", 400, 0.45, 0},
    {"tail_4", "base", 4, "gk", 200, 0.45, 0},
    {"tail_4", "godunov", 4, "godunov", 200, 0.45, 0},
    {"tail_4", "gkr", 4, "gkr", 200, 0.45, 0},
    {"tail_4", "lower_cfl", 4, "gk", 200, 0.3, 0},
    {"tail_4", "refine", 4, "gk", 400, 0.45, 0},

    {"slow_shock", "base", 5, "gk", 200, 0.45, 0},
    {"slow_shock", "godunov", 5, "godunov", 200, 0.45, 0},
    {"slow_shock", "gkr", 5, "gkr", 200, 0.45, 0},
    {"slow_shock", "lower_cfl", 5, "gk", 200, 0.3, 0},
    {"slow_shock", "shift", 5, "gk", 200, 0.45, 0.5},
    {"slow_shock", "refine", 5, "gk", 400, 0.45, 0},

    {"entropy_high", "base", 0, "gk", 200, 0.9, 0},
    {"entropy_high", "lower_cfl", 0, "gk", 200, 0.5, 0},
    {"entropy_high", "refine", 0, "gk", 400, 0.9, 0},
    {"entropy_high", "godunov", 0, "godunov", 200, 0.9, 0},
    {"entropy_high", "gkr", 0, "gkr", 200, 0.9, 0},

    {"entropy_peak", "base", 0, "gkr", 200, 0.5, 0},
    {"entropy_peak", "coarse", 0, "gkr", 100, 0.5, 0},
    {"entropy_peak", "refine", 0, "gkr", 400, 0.5, 0},
    {"entropy_peak", "godunov", 0, "godunov", 200, 0.5, 0},
    {"entropy_peak", "gk", 0, "gk", 200, 0.5, 0},
};

std::ofstream open_csv(const std::filesystem::path& path) {
    std::ofstream file(path);
    if (!file) throw std::runtime_error("Cannot open " + path.string());
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file << std::setprecision(17);
    return file;
}

void optional_value(std::ostream& out, const std::optional<double>& value) {
    if (value) out << *value;
}

void write_trace(std::ostream& out, const Experiment& experiment, const Grid1D& grid,
                 double gamma, double x0, const RunStatistics& stats,
                 const RiemannSolution* solution) {
    const auto m = measure_artifacts(grid, gamma, x0, stats.time, solution);
    out << experiment.artifact << ',' << experiment.variant << ',' << stats.time << ','
        << stats.steps << ',' << stats.replacements << ',' << m.tv_density << ',';
    optional_value(out, m.star_pressure_span);
    out << ',';
    optional_value(out, m.star_pressure_error);
    out << ',' << m.center_energy << ',' << m.max_u_minus_one << ','
        << m.max_p_minus_one << '\n';
}

void write_profiles(std::ostream& out, const Experiment& experiment, const Grid1D& grid,
                    const Config& cfg, double x0, double time,
                    const RiemannSolution* solution, const std::vector<double>& exact_averages) {
    const double pi = std::acos(-1.0);
    const double factor = std::sin(pi * grid.dx) / (pi * grid.dx);
    for (std::size_t i = 0; i < grid.cells.size(); ++i) {
        const double x = grid.face_x(i) + 0.5 * grid.dx;
        const auto w = to_primitive(grid.cells[i], cfg.gamma);
        const double e = w.p / ((cfg.gamma - 1.0) * w.rho);
        const double s = w.p / std::pow(w.rho, cfg.gamma);
        PrimitiveState exact;
        double rho_average;
        if (solution) {
            if (time > 0) {
                exact = sample_solution((x - x0) / time, cfg.left, cfg.right,
                                        cfg.gamma, solution->star, solution->waves);
            } else {
                exact = x <= x0 ? cfg.left : cfg.right;
            }
            rho_average = exact_averages[i];
        } else {
            exact = {1.0 + 0.2 * std::sin(2.0 * pi * (x - time)), 1.0, 1.0};
            rho_average = 1.0 + 0.2 * factor * std::sin(2.0 * pi * (x - time));
        }
        const double exact_e = exact.p / ((cfg.gamma - 1.0) * exact.rho);
        const double exact_s = exact.p / std::pow(exact.rho, cfg.gamma);
        out << experiment.artifact << ',' << experiment.variant << ',' << time << ','
            << i << ',' << x << ',' << w.rho << ',' << w.u << ',' << w.p << ','
            << e << ',' << s << ',' << rho_average << ',' << exact.u << ','
            << exact.p << ',' << exact_e << ',' << exact_s << '\n';
    }
}

void run_one(const Experiment& experiment, const Config& cfg, const RiemannFluxSolver& solver,
             std::ostream& summary, std::ostream& trace, std::ostream& profiles) {
    const bool periodic = experiment.test == 0;
    const double dx = (cfg.x_max - cfg.x_min) / experiment.cells;
    const double x0 = cfg.discontinuity + experiment.shift_cells * dx;
    const double end_time = periodic ? 1.0 : cfg.sample_time;
    auto grid = periodic ? make_entropy_grid(experiment.cells)
                         : make_riemann_grid(experiment.cells, cfg.x_min, cfg.x_max, x0,
                                             cfg.left, cfg.right, cfg.gamma);
    const auto initial = grid;
    const auto exact = periodic ? RiemannResult{} : solve_riemann(cfg.left, cfg.right, cfg.gamma);
    if (!periodic && exact.vacuum.occurs) throw std::runtime_error("Unexpected vacuum");
    const RiemannSolution* solution = periodic ? nullptr : &*exact.solution;
    const auto scheme = make_scheme(experiment.scheme);
    const auto boundary = periodic ? GridBoundary::Periodic : GridBoundary::Transmissive;
    RunStatistics stats;
    write_trace(trace, experiment, grid, cfg.gamma, x0, stats, solution);
    std::string cause;
    const auto start = std::chrono::steady_clock::now();
    try {
        stats = evolve(grid, *scheme, solver, cfg.gamma, experiment.cfl, end_time, boundary,
                       [&](const Grid1D& accepted, const RunStatistics& step) {
                           write_trace(trace, experiment, accepted, cfg.gamma, x0, step, solution);
                       });
    } catch (const EvolutionStopped& stopped) {
        stats = stopped.statistics;
        cause = stopped.what();
    }
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;

    std::vector<double> exact_averages;
    std::optional<double> error;
    std::optional<double> excess;
    if (periodic) {
        const double pi = std::acos(-1.0);
        const double factor = std::sin(pi * grid.dx) / (pi * grid.dx);
        for (std::size_t i = 0; i < grid.cells.size(); ++i) {
            const double x = grid.face_x(i) + 0.5 * grid.dx;
            exact_averages.push_back(1.0 + 0.2 * factor * std::sin(2.0 * pi * (x - stats.time)));
        }
        if (cause.empty()) {
            double sum = 0.0;
            for (std::size_t i = 0; i < grid.cells.size(); ++i)
                sum += std::abs(grid.cells[i].rho - exact_averages[i]);
            error = sum / grid.cells.size();
        }
    } else if (stats.time > 0.0) {
        const auto comparison = compare_density(grid, cfg.left, cfg.right, cfg.gamma, x0, stats.time);
        exact_averages = comparison.exact_averages;
        if (cause.empty()) {
            error = comparison.l1_error;
            excess = comparison.tv_excess();
        }
    } else {
        for (std::size_t i = 0; i < grid.cells.size(); ++i) {
            const double x = grid.face_x(i) + 0.5 * grid.dx;
            exact_averages.push_back(x <= x0 ? cfg.left.rho : cfg.right.rho);
        }
    }

    const auto m = measure_artifacts(grid, cfg.gamma, x0, stats.time, solution);
    summary << experiment.artifact << ',' << experiment.variant << ',' << experiment.test << ','
            << experiment.scheme << ',' << experiment.cells << ',' << experiment.cfl << ','
            << experiment.shift_cells << ',' << x0 << ',' << end_time << ','
            << (cause.empty() ? "ok" : "stopped") << ',' << stats.time << ',' << stats.steps
            << ',' << stats.replacements << ',';
    optional_value(summary, error);
    summary << ',';
    optional_value(summary, excess);
    summary << ',' << m.tv_density << ',';
    optional_value(summary, m.star_pressure_span);
    summary << ',';
    optional_value(summary, m.star_pressure_error);
    summary << ',' << m.center_energy << ',' << m.max_u_minus_one << ','
            << m.max_p_minus_one << ',' << elapsed.count() << ','
            << std::quoted(cause, '"', '"') << '\n';
    write_profiles(profiles, experiment, grid, cfg, x0, stats.time, solution, exact_averages);
    summary.flush();
    trace.flush();
    profiles.flush();
    std::cout << experiment.artifact << '/' << experiment.variant << ": "
              << (cause.empty() ? "ok" : "stopped") << ", steps=" << stats.steps << '\n';
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc > 2) throw std::invalid_argument("Usage: export_part6 [output_directory]");
        const std::filesystem::path dir = argc == 2 ? argv[1] : "output/hw15a_part6";
        std::filesystem::create_directories(dir);
        auto runs = open_csv(dir / "runs.csv");
        auto trace = open_csv(dir / "trace.csv");
        auto profiles = open_csv(dir / "profiles.csv");
        runs << "artifact,variant,test,scheme,N,cfl,shift_cells,x0,t_out,status,time,steps,"
                "replacements,density_L1,TV_excess,TV_density,star_p_span,star_p_error,"
                "center_e,max_abs_u_minus_one,max_abs_p_minus_one,seconds_with_trace,reason\n";
        trace << "artifact,variant,time,steps,replacements,TV_density,star_p_span,"
                 "star_p_error,center_e,max_abs_u_minus_one,max_abs_p_minus_one\n";
        profiles << "artifact,variant,time,index,x,rho,u,p,e,s,rho_exact_avg,u_exact,"
                    "p_exact,e_exact,s_exact\n";

        std::array<Config, 6> configs;
        configs[0] = load_config("examples/toro_1.yaml");
        for (const auto& test : toro_cases()) configs[test.number] = load_config(test.config_file);
        const auto solver = make_solver("exact");
        for (const auto& experiment : experiments) {
            run_one(experiment, configs[experiment.test], *solver, runs, trace, profiles);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
