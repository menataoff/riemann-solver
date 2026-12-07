#include "config.hpp"
#include "density_error.hpp"
#include "euler.hpp"
#include "exact_riemann_solver.hpp"
#include "solver_factory.hpp"
#include "toro_cases.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace {

std::ofstream csv_file(const std::filesystem::path& path) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot open " + path.string());
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out << std::setprecision(17);
    return out;
}

void toro_series(const std::filesystem::path& dir, const RiemannFluxSolver& solver) {
    auto out = csv_file(dir / "toro.csv");
    out << "test,scheme,cfl,N,error,steps,replacements\n";
    auto regions = csv_file(dir / "sod_regions.csv");
    regions << "scheme,cfl,N,contact_L1,shock_L1,other_L1\n";
    for (const auto& test : toro_cases()) {
        const auto cfg = load_config(test.config_file);
        const auto exact = solve_riemann(cfg.left, cfg.right, cfg.gamma);
        for (const std::string name : {"godunov", "gk", "gkr"}) {
            const auto scheme = make_scheme(name);
            const auto cfls = name == "gk" ? std::array<double,2>{0.3, 0.45}
                                           : std::array<double,2>{0.45, 0.9};
            for (double cfl : cfls) {
                for (int n : {100, 200, 400, 800, 1600}) {
                    auto grid = make_riemann_grid(n, cfg.x_min, cfg.x_max, cfg.discontinuity,
                                                  cfg.left, cfg.right, cfg.gamma);
                    const auto run = evolve(grid, *scheme, solver, cfg.gamma, cfl, cfg.sample_time);
                    const auto d = compare_density(grid, cfg.left, cfg.right, cfg.gamma,
                                                   cfg.discontinuity, run.time);
                    out << test.number << ',' << name << ',' << cfl << ',' << n << ','
                        << d.l1_error << ',' << run.steps << ',' << run.replacements << '\n';
                    if (test.number == 1) {
                        // На Соде удар и контакт хорошо разделены. Суммы в двух окнах
                        // и вне них нормируем на полное N, чтобы они складывались в ε.
                        const double xc = cfg.discontinuity + run.time * exact.solution->star.u;
                        const double xs = cfg.discontinuity + run.time * exact.solution->waves.right.speed;
                        double contact = 0, shock = 0, other = 0;
                        for (int i = 0; i < n; ++i) {
                            const double x = grid.face_x(i) + 0.5 * grid.dx;
                            const double e = std::abs(grid.cells[i].rho - d.exact_averages[i]) / n;
                            if (std::abs(x-xc) <= 0.04) contact += e;
                            else if (std::abs(x-xs) <= 0.04) shock += e;
                            else other += e;
                        }
                        regions << name << ',' << cfl << ',' << n << ',' << contact << ','
                                << shock << ',' << other << '\n';
                    }
                }
            }
        }
        out.flush();
        std::cout << "Toro " << test.number << " complete" << std::endl;
    }
}

void entropy_series(const std::filesystem::path& dir, const RiemannFluxSolver& solver) {
    auto out = csv_file(dir / "entropy.csv");
    out << "scheme,cfl,N,error,max_du,max_dp,steps,replacements,time,status,reason\n";
    auto profiles = csv_file(dir / "entropy_profiles.csv");
    profiles << "scheme,cfl,N,x,rho,exact\n";
    for (const std::string name : {"godunov", "gk", "gkr"}) {
        const auto scheme = make_scheme(name);
        for (double cfl : {0.3, 0.5, 0.9}) {
            for (int n = 25; n <= 1600; n *= 2) {
                const auto initial = make_entropy_grid(n);
                auto grid = initial;
                RunStatistics run;
                std::string cause;
                try {
                    run = evolve(grid, *scheme, solver, 1.4, cfl, 1.0, GridBoundary::Periodic);
                } catch (const EvolutionStopped& failure) {
                    run = failure.statistics;
                    cause = failure.what();
                }
                // За один период волна вернулась к исходным средним. Проверяем
                // также скорость и давление во всех ячейках конечного слоя.
                double error = 0, du = 0, dp = 0;
                for (int i = 0; i < n; ++i) {
                    const auto w = to_primitive(grid.cells[i], 1.4);
                    const double ref = initial.cells[i].rho;
                    error += std::abs(w.rho - ref) / n;
                    du = std::max(du, std::abs(w.u - 1));
                    dp = std::max(dp, std::abs(w.p - 1));
                    if (n == 200 && cause.empty()) profiles << name << ',' << cfl << ',' << n << ','
                        << grid.face_x(i) + 0.5*grid.dx << ',' << w.rho << ',' << ref << '\n';
                }
                out << name << ',' << cfl << ',' << n << ',';
                // После остановки u и p относятся к последнему принятому слою.
                // Ошибку за полный период можно записать только при t = 1.
                if (cause.empty()) out << error;
                out << ',' << du << ',' << dp << ',' << run.steps << ',' << run.replacements
                    << ',' << run.time << ',' << (cause.empty() ? "ok" : "stopped")
                    << ',' << std::quoted(cause, '"', '"') << '\n';
            }
            out.flush();
            std::cout << name << " entropy CFL " << cfl << " complete" << std::endl;
        }
    }
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc > 2) throw std::invalid_argument("Usage: export_part4 [all|toro|entropy]");
        const std::string series = argc == 2 ? argv[1] : "all";
        if (series != "all" && series != "toro" && series != "entropy")
            throw std::invalid_argument("Unknown series: " + series);
        const std::filesystem::path dir = "output/hw15a_part4";
        std::filesystem::create_directories(dir);
        const auto solver = make_solver("exact");
        if (series != "entropy") toro_series(dir, *solver);
        if (series != "toro") entropy_series(dir, *solver);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
