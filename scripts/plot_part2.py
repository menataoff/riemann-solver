"""Строит пять сравнений Торо и таблицу толщин волн из результатов export_part2."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np

from part2_waves import exact_fronts, exact_line, transition_widths
from plot_profiles import read_metadata


SCHEMES = {
    "godunov": ("Годунов", "#28689a", "-", "o"),
    "gk": ("ГК", "#b25113", "--", "^"),
    "gkr": ("ГКР", "#087864", "-.", "s"),
}
FIELDS = {"rho": "Плотность ρ", "u": "Скорость u", "p": "Давление p", "e": "Удельная внутренняя энергия e"}
CASE_TITLES = ["Задача Сода", "Два веера разрежения", "Сильная правая ударная волна",
               "Сильная левая ударная волна", "Две ударные волны"]
# Нижние две панели показывают те же точки вблизи волн. На общей шкале
# вариации порядка процента за ударом и давление в центре теста 2 почти сливаются.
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

    fig, axes = plt.subplots(3, 2, figsize=(9.0, 7.7), gridspec_kw={"height_ratios": [1, 1, 0.84]})
    fig.subplots_adjust(left=0.082, right=0.978, bottom=0.066, top=0.834, hspace=0.64, wspace=0.27)
    fig.suptitle(f"Торо {number}. {CASE_TITLES[number - 1]}", y=0.985, fontsize=14)
    fig.text(0.5, 0.923, f"N = 200     CFL = 0,45     t = {time:g}".replace(".", ","),
             ha="center", color="#45525e", fontsize=10)

    whole = (float(meta["x_min"]), float(meta["x_max"]))
    panels = [(field, title, whole, None) for field, title in FIELDS.items()] + ZOOMS[number]
    for k, (ax, (field, title, xlim, ylim)) in enumerate(zip(axes.flat, panels)):
        # Чёрная линия — точечный эталон. Маркеры отмечают данные в центрах
        # ячеек; разные формы и штрихи помогают различать совпадающие профили.
        for j, (name, (label, color, line, marker)) in enumerate(SCHEMES.items()):
            d = profiles[name]
            ax.plot(d["x"], d[field], color=color, ls=line, marker=marker, lw=1.3,
                    ms=2.8, markerfacecolor="white", markeredgewidth=0.7,
                    markevery=(j, 9) if k < 4 else (j % 2, 2), label=label)
        ax.plot(*curves[field], color="#21262a", lw=1.3, label="Точное решение", zorder=4)
        ax.set_xlim(*xlim)
        if ylim is not None:
            ax.set_ylim(*ylim)
        if k == 0:
            for front in fronts:
                ax.axvline(front.x, lw=0.75, ls=":", color="#6f7880", zorder=0)
        ax.set_title(title, loc="left", fontsize=10.4, pad=4)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        if k >= 4:
            ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
            ax.set_facecolor("#f6f8fa")
        else:
            ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
        fmt = FuncFormatter(lambda value, _: f"{value:g}".replace(".", ","))
        ax.xaxis.set_major_formatter(fmt)
        ax.yaxis.set_major_formatter(fmt)
        ax.tick_params(labelsize=8, length=3, color="#77818a")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.2)
        if k >= 4:
            ax.set_xlabel("x", fontsize=9, labelpad=1)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.906), ncol=4,
               frameon=False, handlelength=2.8, columnspacing=2, fontsize=9.7)
    fig.savefig(figure_dir / f"toro_{number}.png", dpi=180, facecolor="white",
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
    print(f"Пять рисунков в {args.figure_dir}, измерения в {args.data_dir / 'wave_widths.csv'}")


if __name__ == "__main__":
    main()
