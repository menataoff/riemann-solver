#include "artifact_metrics.hpp"
#include "euler.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace {

// Координата внутренней границы каждой волны: для удара один фронт,
// для разрежения хвост веера, ближайший к контактному разрыву.
double inner_speed(const WaveInfo& wave) {
    return wave.type == WaveType::Shock ? wave.speed : wave.tail_speed;
}

} // namespace

ArtifactMetrics measure_artifacts(const Grid1D& grid, double gamma, double x0, double time,
                                  const RiemannSolution* solution) {
    ArtifactMetrics result;
    std::vector<PrimitiveState> states;
    states.reserve(grid.cells.size());
    double closest = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < grid.cells.size(); ++i) {
        const PrimitiveState w = to_primitive(grid.cells[i], gamma);
        states.push_back(w);
        if (i > 0) result.tv_density += std::abs(w.rho - states[i - 1].rho);
        result.max_u_minus_one = std::max(result.max_u_minus_one, std::abs(w.u - 1.0));
        result.max_p_minus_one = std::max(result.max_p_minus_one, std::abs(w.p - 1.0));
        const double x = grid.face_x(i) + 0.5 * grid.dx;
        if (std::abs(x - x0) < closest) {
            closest = std::abs(x - x0);
            result.center_energy = w.p / ((gamma - 1.0) * w.rho);
        }
    }

    if (!solution || time <= 0.0) return result;

    // В звёздной области точное давление постоянно. Отступаем от каждой
    // волны и контакта, чтобы не спутать ширину численного фронта со следом
    // или колебанием на плато. Рассматриваем обе стороны контакта отдельно.
    const double contact = x0 + solution->star.u * time;
    const double left = x0 + inner_speed(solution->waves.left) * time;
    const double right = x0 + inner_speed(solution->waves.right) * time;
    for (const auto& interval : {std::pair<double, double>{left, contact},
                                 std::pair<double, double>{contact, right}}) {
        const double width = interval.second - interval.first;
        if (width <= 6.0 * grid.dx) continue;
        const double guard = std::max(2.0 * grid.dx, 0.1 * width);
        double low = std::numeric_limits<double>::infinity();
        double high = -std::numeric_limits<double>::infinity();
        double error = 0.0;
        int count = 0;
        for (std::size_t i = 0; i < states.size(); ++i) {
            const double x = grid.face_x(i) + 0.5 * grid.dx;
            if (x <= interval.first + guard || x >= interval.second - guard) continue;
            low = std::min(low, states[i].p);
            high = std::max(high, states[i].p);
            error = std::max(error, std::abs(states[i].p - solution->star.p));
            ++count;
        }
        if (count < 3) continue;
        const double span = high - low;
        result.star_pressure_span = std::max(result.star_pressure_span.value_or(0.0), span);
        result.star_pressure_error = std::max(result.star_pressure_error.value_or(0.0), error);
    }
    return result;
}
