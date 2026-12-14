#include "config.hpp"
#include "density_error.hpp"
#include "finite_volume.hpp"
#include "solver_factory.hpp"
#include "toro_cases.hpp"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace {

// Проходим весь список даже после разрушения одного расчёта. На разрывном
// решении критерий по TV может выполниться снова при большем CFL.
constexpr double cfl_values[] = {0.3, 0.4, 0.5, 0.55, 0.6, 0.65,
                                 0.7, 0.75, 0.8, 0.9, 1.0, 1.1};

std::ofstream open_csv(const std::filesystem::path& path) {
    std::ofstream file(path);
    if (!file) throw std::runtime_error("Cannot open " + path.string());
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file << std::setprecision(17);
    return file;
}

void run_series(int test, const Config& config, int cells, const RiemannFluxSolver& solver,
                const std::filesystem::path& directory, std::ostream& summary) {
    const auto initial = make_riemann_grid(cells, config.x_min, config.x_max, config.discontinuity,
                                           config.left, config.right, config.gamma);
    // В п. 3.2 профили нужны для тестов 1–4 на основной сетке. В первой
    // строке стоят координаты центров, каждая следующая строка — один профиль.
    std::ofstream profiles;
    if (cells == 400 && test <= 4) {
        profiles = open_csv(directory / ("rho_toro_" + std::to_string(test) + ".csv"));
        profiles << "scheme,cfl,time";
        for (int i = 0; i < cells; ++i) profiles << ',' << initial.face_x(i) + 0.5 * initial.dx;
        profiles << '\n';
        const auto reference = compare_density(initial, config.left, config.right, config.gamma,
                                               config.discontinuity, config.sample_time);
        profiles << "exact,," << config.sample_time;
        for (double rho : reference.exact_averages) profiles << ',' << rho;
        profiles << '\n';
    }

    for (const char* name : {"godunov", "gk", "gkr"}) {
        const auto scheme = make_scheme(name);
        for (double cfl : cfl_values) {
            auto grid = initial; // Каждое значение CFL начинает с одного и того же разрыва.
            RunStatistics run;
            std::string cause;
            try {
                run = evolve(grid, *scheme, solver, config.gamma, cfl, config.sample_time);
            } catch (const EvolutionStopped& stopped) {
                run = stopped.statistics;
                cause = stopped.what();
            }

            summary << test << ',' << cells << ',' << name << ',' << std::setprecision(3) << cfl
                    << ',' << (cause.empty() ? "ok" : "stopped") << ',' << std::setprecision(17)
                    << config.sample_time << ',' << run.time << ',' << run.steps << ',' << run.replacements;
            if (cause.empty()) {
                const auto density = compare_density(grid, config.left, config.right, config.gamma,
                                                     config.discontinuity, run.time);
                summary << ',' << density.l1_error << ',' << density.tv_numerical << ','
                        << density.tv_exact << ',' << density.tv_excess();
            } else {
                // Ошибка и TV в момент вывода неизвестны, если до него не дошли.
                summary << ",,,,";
            }
            summary << ',' << std::quoted(cause, '"', '"') << '\n';

            if (profiles.is_open()) {
                // При остановке сохраняем последний принятый слой с его собственным временем.
                profiles << name << ',' << std::setprecision(3) << cfl << ',' << std::setprecision(17) << run.time;
                for (const auto& cell : grid.cells) profiles << ',' << cell.rho;
                profiles << '\n';
            }
        }
    }
    if (profiles.is_open()) profiles.close();
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        if (argc > 2) throw std::invalid_argument("Usage: export_part3 [output_directory]");
        const std::filesystem::path directory = argc == 2 ? argv[1] : "output/hw15a_part3";
        std::filesystem::create_directories(directory);
        auto summary = open_csv(directory / "runs.csv");
        summary << "test,N,scheme,cfl,status,t_out,time,steps,replacements,"
                   "density_L1,TV,TV_exact,TV_excess,reason\n";
        for (const auto& test : toro_cases()) {
            const Config config = load_config(test.config_file);
            const auto solver = make_solver(config.solver_name);
            for (int cells : {200, 400, 800}) {
                // Тест 5 входит в основной перебор, а зависимость от сетки проверяется на тестах 1–4.
                if (test.number == 5 && cells != 400) continue;
                run_series(test.number, config, cells, *solver, directory, summary);
                std::cout << "Toro " << test.number << ", N=" << cells << ": 36 runs\n";
            }
        }
        summary.close();
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
