#pragma once

#include "state.hpp"

// W = (rho, u, p), Q = (rho, rho*u, rho*E). Поле energy хранит энергию
// единицы объёма. Именно Q усредняется и обновляется в конечном объёме.
ConservativeState to_conservative(const PrimitiveState& w, double gamma);
PrimitiveState to_primitive(const ConservativeState& q, double gamma);

// Физический поток (15.23) от одного уже известного W, для предиктора ГКР.
Flux euler_flux(const PrimitiveState& w, double gamma);

// Баланс (15.4). Левый поток входит в ячейку, правый выходит из неё.
ConservativeState update_by_flux(const ConservativeState& q, const Flux& left,
                                 const Flux& right, double dt_over_dx);
