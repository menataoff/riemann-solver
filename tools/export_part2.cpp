#include "config.hpp"
#include "exact_riemann_solver.hpp"
#include "export_case.hpp"
#include "grid_case.hpp"
#include "profile_export.hpp"
#include "toro_cases.hpp"

#include <filesystem>
#include <iostream>
#include <stdexcept>

int main(int argc, char* argv[]) {
    try {
        if (argc > 2) throw std::invalid_argument("Usage: export_part2 [output_directory]");
        const std::filesystem::path root = argc == 2 ? argv[1] : "output/hw15a_part2";
        for (const ToroCase& test : toro_cases()) {
            // Состояния, положение разрыва и индивидуальное время вывода берём
            // из тех же пяти YAML, по которым проверяется точный решатель.
            Config config = load_config(test.config_file);
            const auto directory = root / ("toro_" + std::to_string(test.number));
            const auto exact = solve_riemann(config.left, config.right, config.gamma);
            if (!exact.solution) throw std::runtime_error("Vacuum in Toro test " + std::to_string(test.number));
            write_case_metadata(directory, config, *exact.solution);
            write_profile_csv(directory, config, *exact.solution, 1001);

            // Часть 2 сравнивает только выбор схемы. Сетка и число Куранта общие.
            config.cell_count = 200;
            config.cfl = 0.45;
            config.output_destination = "file";
            for (const std::string scheme : {"godunov", "gk", "gkr"}) {
                config.scheme_name = scheme;
                config.output_file = (directory / (scheme + ".csv")).string();
                run_grid_case(config);
            }
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}
