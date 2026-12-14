"""Строит пять сравнений Торо и таблицу толщин волн из результатов export_part2."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from part2_waves import exact_fronts, exact_line, transition_widths
from plot_profiles import read_metadata


SCHEMES = {
    "godunov": ("Годунов", "#245f91"),
    "gk": ("ГК", "#bb591f"),
    "gkr": ("ГКР", "#15796c"),
}
FIELDS = {"rho": "Плотность ρ", "u": "Скорость u", "p": "Давление p", "e": "Удельная внутренняя энергия e"}
CASE_TITLES = ["Задача Сода", "Два веера разрежения", "Сильная правая ударная волна",
               "Сильная левая ударная волна", "Две ударные волны"]
# Увеличения сохраняем отдельным рисунком: четыре основные величины
# остаются видны без дополнительных панелей и декоративных элементов.
ZOOMS = {
    1: [("rho", "Контакт · плотность", (0.66, 0.80), (0.25, 0.44)),
        ("u", "За правым ударом · скорость", (0.78, 0.93), (0.9245, 0.931))],
    2: [("p", "Область низкого давления", (0.435, 0.565), (0.00155, 0.0045)),
        ("e", "Центр разлёта · внутренняя энергия", (0.40, 0.60), (0.15, 0.94))],
    3: [("rho", "Сжатый слой · плотность", (0.68, 0.81), (0.2, 6.35)),
        ("u", "Хвост разрежения · скорость", (0.335, 0.515), (19.45, 20.15))],
    4: [("rho", "Сжатый слой · плотность", (0.21, 0.335), (0.2, 6.35)),
        ("u", "Хвост разрежения · скорость", (0.49, 0.65), (-6.40, -6.14))],
    5: [("rho", "За левым ударом · плотность", (0.53, 0.70), (14.0, 14.46)),
        ("p", "За левым ударом · давление", (0.53, 0.70), (1667, 1707))],
}


def read_grid(path: Path, time: float) -> np.ndarray:
    with path.open(encoding="utf-8") as file:
        settings = dict(item.split("=") for item in file.readline().split()[1:])
        file.readline()  # Строка диагностик предшествует заголовкам столбцов.
        data = np.genfromtxt(file, delimiter=",", names=True)
    if (settings["scheme"] != path.stem or int(settings["N"]) != len(data) or len(data) != 200
            or float(settings["CFL"]) != 0.45 or float(settings["t"]) != time):
        raise ValueError(f"{path}: параметры профиля отличаются от условий части 2")
    return data


def plot_case(directory: Path, figure_dir: Path, number: int) -> list[dict]:
    meta = read_metadata(directory / "metadata.csv")
    time = float(meta["t_out"])
    profiles = {name: read_grid(directory / f"{name}.csv", time) for name in SCHEMES}
    exact = np.genfromtxt(directory / "profile.csv", delimiter=",", names=True)
    fronts = exact_fronts(meta)
    curves = {field: exact_line(exact, fronts, field) for field in FIELDS}

    def draw(ax, field, title, xlim=None, ylim=None):
        for name, (label, color) in SCHEMES.items():
            d = profiles[name]
            ax.plot(d["x"], d[field], color=color, lw=1.25, label=label)
        ax.plot(*curves[field], color="black", ls="--", lw=1.1, label="Точное решение")
        ax.set(title=title, xlabel="x")
        if xlim is not None:
            ax.set_xlim(*xlim)
        if ylim is not None:
            ax.set_ylim(*ylim)
        ax.grid(alpha=0.2)

    fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.7), layout="constrained")
    for ax, (field, title) in zip(axes.flat, FIELDS.items()):
        draw(ax, field, title, (float(meta["x_min"]), float(meta["x_max"])))
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(f"Торо {number}. {CASE_TITLES[number - 1]}")
    fig.savefig(figure_dir / f"toro_{number}.png", dpi=180, facecolor="white",
                metadata={"Software": "Matplotlib · scripts/plot_part2.py"})
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.3), layout="constrained")
    for ax, (field, title, xlim, ylim) in zip(axes, ZOOMS[number]):
        draw(ax, field, title, xlim, ylim)
    fig.savefig(figure_dir / f"toro_{number}_detail.png", dpi=180, facecolor="white",
                metadata={"Software": "Matplotlib · scripts/plot_part2.py"})
    plt.close(fig)

    rows = []
    for front in fronts:
        for name, profile in profiles.items():
            row = {"test": number, "wave": front.name, "x_exact": front.x, "field": front.field, "scheme": name}
            row.update(transition_widths(profile, front))
            rows.append(row)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("output/hw15a_part2"))
    parser.add_argument("--figure-dir", type=Path, default=Path("docs/figures/hw15a_part2"))
    args = parser.parse_args()
    args.figure_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for number in range(1, 6):
        rows.extend(plot_case(args.data_dir / f"toro_{number}", args.figure_dir, number))
    # Пустое поле означает, что численный профиль не достиг заданного уровня.
    with (args.data_dir / "wave_widths.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "" if isinstance(v, float) and not math.isfinite(v) else v for k, v in row.items()})
    print(f"Пять основных рисунков и пять увеличений в {args.figure_dir}; измерения в {args.data_dir / 'wave_widths.csv'}")


if __name__ == "__main__":
    main()
