"""Положение точных разрывов и ширина численного перехода в ячейках."""

from dataclasses import dataclass
import math

import numpy as np


@dataclass
class Front:
    name: str
    x: float
    left: dict[str, float]     # Точные односторонние пределы при увеличении x.
    right: dict[str, float]
    window: tuple[float, float]

    @property
    def field(self) -> str:
        # Давление непрерывно на контакте, поэтому отделяет удар от соседнего контакта.
        return "rho" if self.name == "contact" else "p"


def exact_fronts(meta: dict[str, str]) -> list[Front]:
    x0, time, gamma = (float(meta[k]) for k in ("x0", "t_out", "gamma"))

    def position(key: str) -> float:
        return x0 + time * float(meta[key])

    def state(rho: str, u: str, p: str) -> dict[str, float]:
        r, v, pressure = (float(meta[k]) for k in (rho, u, p))
        return {"rho": r, "u": v, "p": pressure, "e": pressure / ((gamma - 1) * r)}

    star_left = state("rho_star_left", "u_star", "p_star")
    star_right = state("rho_star_right", "u_star", "p_star")
    contact = position("u_star")
    left_shock = meta["left_type"] == "shock"
    right_shock = meta["right_type"] == "shock"
    left_x = position("left_speed" if left_shock else "left_tail")
    right_x = position("right_speed" if right_shock else "right_tail")

    # Ограничиваем поиск соседней точной волной. В тесте 2 плотности по обе
    # стороны контактной характеристики равны, измеряемого скачка там нет.
    fronts = []
    if left_shock:
        fronts.append(Front("left_shock", left_x, state("left_rho", "left_u", "left_p"),
                            star_left, (float(meta["x_min"]), contact)))
    if not math.isclose(star_left["rho"], star_right["rho"], rel_tol=1e-12):
        fronts.append(Front("contact", contact, star_left, star_right, (left_x, right_x)))
    if right_shock:
        fronts.append(Front("right_shock", right_x, star_right, state("right_rho", "right_u", "right_p"),
                            (contact, float(meta["x_max"]))))
    return fronts


def transition_widths(profile: np.ndarray, front: Front) -> dict[str, float]:
    """Ширины 10–90% и 25–75% точного скачка, включая убывающий переход."""
    x = profile["x"]
    dx = x[1] - x[0]
    field = front.field
    left, right = front.left[field], front.right[field]
    z = (profile[field] - left) / (right - left)  # Слева уровень 0, справа 1.

    def crossings(level: float) -> np.ndarray:
        i = np.flatnonzero((z[:-1] < level) & (level <= z[1:]))
        # Линейная интерполяция между центрами ячеек даёт дробную ширину в Δx.
        points = x[i] + (x[i + 1] - x[i]) * (level - z[i]) / (z[i + 1] - z[i])
        return points[(front.window[0] <= points) & (points <= front.window[1])]

    middle = crossings(0.5)
    anchor = min(middle, key=lambda point: abs(point - front.x), default=math.nan)
    result = {}
    for low, high in ((10, 90), (25, 75)):
        # Выбираем пересечения вокруг одного фронта. Когда площадка не достигает
        # уровня, оставляем пропуск вместо ширины до другой волны.
        start = max((p for p in crossings(low / 100) if p <= anchor), default=math.nan)
        end = min((p for p in crossings(high / 100) if p >= anchor), default=math.nan)
        result[f"x{low}"] = start
        result[f"x{high}"] = end
        result[f"cells_{low}_{high}"] = (end - start) / dx
    return result


def exact_line(profile: np.ndarray, fronts: list[Front], field: str) -> tuple[np.ndarray, np.ndarray]:
    # Равномерный профиль подробно описывает веера. На каждом разрыве вставляем
    # два точных предела с одинаковой координатой, чтобы нарисовать вертикаль.
    x = profile["x"]
    keep = np.ones(len(x), dtype=bool)
    extra_x, extra_y = [], []
    for front in fronts:
        keep &= ~np.isclose(x, front.x, rtol=0.0, atol=1e-14)
        extra_x.extend((front.x, front.x))
        extra_y.extend((front.left[field], front.right[field]))
    x = np.concatenate((x[keep], extra_x))
    y = np.concatenate((profile[field][keep], extra_y))
    order = np.argsort(x, kind="stable")  # Левый предел раньше правого.
    return x[order], y[order]
