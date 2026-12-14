#include "config.hpp"
#include "density_error.hpp"
#include "finite_volume.hpp"
#include "solver_factory.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace {

struct Method {
    const char* name;
    double cfl;
};

// Общие максимумы по тестам 1–4 из части 3. Одинаковый набор для обеих задач.
constexpr std::array<Method, 3> methods{{{"godunov", 1.0}, {"gk", 0.4}, {"gkr", 1.0}}};

void measure(std::ostream& out, const Config& cfg, const RiemannFluxSolver& solver,
             bool periodic, int n) {
    const auto initial = periodic ? make_entropy_grid(n)
        : make_riemann_grid(n, cfg.x_min, cfg.x_max, cfg.discontinuity, cfg.left, cfg.right, cfg.gamma);
    const auto boundary = periodic ? GridBoundary::Periodic : GridBoundary::Transmissive;
    const double end_time = periodic ? 1.0 : cfg.sample_time;
    for (int repeat = 0; repeat < 3; ++repeat) {
        for (int i = 0; i < 3; ++i) {
            // За три повтора каждая схема один раз идёт первой, второй и третьей.
            const auto method = methods[(i + repeat) % methods.size()];
            const auto scheme = make_scheme(method.name);
            auto grid = initial;
            RunStatistics stats;
            std::string cause;
            // Время включает весь цикл шагов. Копирование начальной сетки,
            // вычисление эталона и запись строки происходят за пределами таймера.
            const auto start = std::chrono::steady_clock::now();
            try {
                stats = evolve(grid, *scheme, solver, cfg.gamma, method.cfl, end_time, boundary);
            } catch (const EvolutionStopped& failure) {
                stats = failure.statistics;
                cause = failure.what();
            }
            const auto finish = std::chrono::steady_clock::now();
            const std::chrono::duration<double> elapsed = finish - start;
            out << (periodic ? "entropy" : "sod") << ',' << method.name << ',' << method.cfl
                << ',' << n << ',' << repeat + 1 << ',' << elapsed.count() << ',' << stats.steps
                << ',' << stats.time << ',' << stats.replacements << ',';
            if (cause.empty()) {
                double error = 0.0;
                if (periodic) {
                    // После одного оборота точные средние совпадают с начальными.
                    for (int j = 0; j < n; ++j)
                        error += std::abs(grid.cells[j].rho - initial.cells[j].rho) / n;
                } else {
                    error = compare_density(grid, cfg.left, cfg.right, cfg.gamma,
                                            cfg.discontinuity, stats.time).l1_error;
                }
                out << error;
            }
            out << ',' << std::quoted(cause, '"', '"') << '\n';
        }
    }
    out.flush();
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc > 2) throw std::invalid_argument("Usage: export_part5 [output_directory]");
        const std::filesystem::path dir = argc == 2 ? argv[1] : "output/hw15a_part5";
        std::filesystem::create_directories(dir);
        std::ofstream out(dir / "timings.csv");
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out << std::setprecision(17)
            << "case,scheme,cfl,N,repeat,seconds,steps,time,replacements,error,reason\n";
        const auto sod = load_config("examples/toro_1.yaml");
        const auto solver = make_solver(sod.solver_name);
        for (int n : {100, 200, 400, 800, 1600, 3200}) {
            for (bool periodic : {false, true}) {
                measure(out, sod, *solver, periodic, n);
                std::cout << (periodic ? "entropy" : "sod") << " N=" << n << std::endl;
            }
        }
        out.close();
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
