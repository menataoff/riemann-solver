#include "grid_scheme.hpp"
#include "euler.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {

class GodunovScheme : public GridScheme {
public:
    CellEdges reconstruct(const CellStencil& cell, double, double, std::size_t&) const override {
        // В первом порядке распределение в ячейке постоянно, формула (15.6).
        return {cell.center, cell.center};
    }
};

double limited_increment(double left, double center, double right) {
    const double backward = center - left;
    const double forward = right - center;
    if (!std::isfinite(backward) || !std::isfinite(forward)) {
        throw std::domain_error("non-finite difference in minmod");
    }
    // Minmod (15а.4) берёт меньшую по модулю разность одного знака.
    // На экстремуме или рядом с плато наклон равен нулю.
    if (backward > 0.0 && forward > 0.0) return std::min(backward, forward);
    if (backward < 0.0 && forward < 0.0) return std::max(backward, forward);
    return 0.0;
}

PrimitiveState kolgan_increment(const CellStencil& cell) {
    return {limited_increment(cell.left.rho, cell.center.rho, cell.right.rho),
            limited_increment(cell.left.u,   cell.center.u,   cell.right.u),
            limited_increment(cell.left.p,   cell.center.p,   cell.right.p)};
}

PrimitiveState edge_value(const PrimitiveState& center, const PrimitiveState& increment,
                          double weight, const PrimitiveState& first_order, std::size_t& replacements) {
    const PrimitiveState w{center.rho + weight * increment.rho,
                           center.u   + weight * increment.u,
                           center.p   + weight * increment.p};
    if (!std::isfinite(w.rho) || !std::isfinite(w.u) || !std::isfinite(w.p)) {
        throw std::domain_error("non-finite reconstructed face state");
    }
    if (w.rho <= 0.0 || w.p <= 0.0) {
        // Пункт 1.5. Возвращаем всю тройку Годунова с этой стороны грани.
        // У соседней ячейки своё значение, и оно проверяется отдельно.
        ++replacements;
        return first_order;
    }
    return w;
}

CellEdges linear_edges(const PrimitiveState& center, const PrimitiveState& increment,
                       const PrimitiveState& first_order, std::size_t& replacements) {
    // В (15а.2) приращение относится к ширине ячейки, до каждой грани — полшага по x.
    return {edge_value(center, increment, -0.5, first_order, replacements),
            edge_value(center, increment,  0.5, first_order, replacements)};
}

class KolganScheme : public GridScheme {
public:
    CellEdges reconstruct(const CellStencil& cell, double, double, std::size_t& replacements) const override {
        return linear_edges(cell.center, kolgan_increment(cell), cell.center, replacements);
    }
};

class RodionovScheme : public GridScheme {
public:
    CellEdges reconstruct(const CellStencil& cell, double gamma, double dt_over_dx,
                          std::size_t& replacements) const override {
        const PrimitiveState increment = kolgan_increment(cell);
        const CellEdges old = linear_edges(cell.center, increment, cell.center, replacements);

        // Предиктор (15а.15) смотрит изнутри одной ячейки на обе её грани.
        // На полный шаг получаем предварительное Q обычными физическими потоками.
        const Flux left = euler_flux(old.left, gamma);
        const Flux right = euler_flux(old.right, gamma);
        const ConservativeState predicted_q = update_by_flux(cell.average, left, right, dt_over_dx);
        const PrimitiveState predicted = to_primitive(predicted_q, gamma);

        // В (15а.16) усредняются плотность, скорость и давление. Переход Q -> W
        // нелинеен, поэтому порядок преобразования и усреднения существенен.
        const PrimitiveState half{0.5 * cell.center.rho + 0.5 * predicted.rho,
                                  0.5 * cell.center.u   + 0.5 * predicted.u,
                                  0.5 * cell.center.p   + 0.5 * predicted.p};
        // Корректор (15а.17) использует тот же наклон со слоя n. Задачу Римана
        // между соседями решит общий цикл по граням, когда готовы все ячейки.
        return linear_edges(half, increment, cell.center, replacements);
    }
};

} // namespace

std::unique_ptr<GridScheme> make_scheme(const std::string& name) {
    if (name == "godunov") return std::make_unique<GodunovScheme>();
    if (name == "gk") return std::make_unique<KolganScheme>();
    if (name == "gkr") return std::make_unique<RodionovScheme>();
    throw std::invalid_argument("Unknown grid scheme: " + name);
}
