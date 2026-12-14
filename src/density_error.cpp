#include "density_error.hpp"
#include "exact_riemann_solver.hpp"
#include "sample_solution.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {

// В ударной волне и на контакте плотность разрывна. Разрезаем ячейку точно
// по положению волны, чтобы квадратура учитывала длину каждой части ячейки.
// Границы веера также отделяют гладкие участки с разными формулами W(S).
void add_wave_positions(std::vector<double>& points, const WaveInfo& wave, double x0, double time) {
    if (wave.type == WaveType::Shock) {
        points.push_back(x0 + time * wave.speed);
    } else {
        points.push_back(x0 + time * wave.head_speed);
        points.push_back(x0 + time * wave.tail_speed);
    }
}

} // namespace

double density_total_variation(const Grid1D& grid) {
    double variation = 0.0;
    for (std::size_t i = 1; i < grid.cells.size(); ++i) {
        variation += std::abs(grid.cells[i].rho - grid.cells[i - 1].rho);
    }
    return variation;
}

DensityComparison compare_density(const Grid1D& grid, const PrimitiveState& left,
                                  const PrimitiveState& right, double gamma,
                                  double discontinuity, double time) {
    if (grid.cells.empty() || !std::isfinite(time) || time <= 0.0) {
        throw std::invalid_argument("density comparison needs a nonempty grid and positive output time");
    }
    // Точная задача одна на всю область. Для каждой точки меняется лишь луч S.
    const auto exact = solve_riemann(left, right, gamma);
    if (exact.vacuum.occurs) throw std::runtime_error("exact density reference unavailable for vacuum");
    const auto& solution = *exact.solution;
    std::vector<double> points{discontinuity + time * solution.star.u};
    add_wave_positions(points, solution.waves.left, discontinuity, time);
    add_wave_positions(points, solution.waves.right, discontinuity, time);
    std::sort(points.begin(), points.end());

    // Формула средних прямоугольников, 16 точек на каждый гладкий участок.
    auto density_integral = [&](double a, double b) {
        constexpr int points_per_interval = 16;
        const double h = (b - a) / points_per_interval;
        double sum = 0.0;
        for (int k = 0; k < points_per_interval; ++k) {
            const double x = a + (k + 0.5) * h;
            const double ray = (x - discontinuity) / time;
            sum += sample_solution(ray, left, right, gamma, solution.star, solution.waves).rho;
        }
        return h * sum;
    };

    DensityComparison result;
    result.exact_averages.reserve(grid.cells.size());
    for (std::size_t i = 0; i < grid.cells.size(); ++i) {
        const double a = grid.face_x(i);
        const double b = grid.face_x(i + 1);
        double start = a;
        double integral = 0.0;
        for (double x : points) {
            if (start < x && x < b) {
                integral += density_integral(start, x);
                start = x;
            }
        }
        integral += density_integral(start, b);
        const double reference = integral / (b - a);
        const double numerical = grid.cells[i].rho;
        result.exact_averages.push_back(reference);
        result.l1_error += std::abs(numerical - reference);
        // Пункт 1.7 суммирует только скачки между соседними физическими ячейками.
        if (i > 0) {
            result.tv_exact += std::abs(reference - result.exact_averages[i - 1]);
        }
    }
    result.l1_error /= grid.cells.size();
    result.tv_numerical = density_total_variation(grid);
    return result;
}
