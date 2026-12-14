#pragma once

#include "state.hpp"

#include <cstddef>
#include <memory>
#include <string>

// Три соседних W на слое n и исходное консервативное среднее центральной ячейки.
struct CellStencil {
    const PrimitiveState& left;
    const PrimitiveState& center;
    const PrimitiveState& right;
    const ConservativeState& average;
};

// Оба значения взяты ИЗ одной ячейки, на её левой и правой гранях.
struct CellEdges {
    PrimitiveState left;
    PrimitiveState right;
};

class GridScheme {
public:
    virtual ~GridScheme() = default;
    virtual CellEdges reconstruct(const CellStencil& cell, double gamma, double dt_over_dx,
                                  std::size_t& replacements) const = 0;
};

std::unique_ptr<GridScheme> make_scheme(const std::string& name);
