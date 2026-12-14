"""Контрольные профили и история артефактов из части 6."""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("output/hw15a_part6")
FIG = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("docs/figures/hw15a_part6")
NAMES = {"base": "Исходный", "godunov": "Годунов", "gk": "ГК",
         "gkr": "ГКР", "lower_cfl": "Меньший CFL", "gkr_lower_cfl": "ГКР, CFL 1,0",
         "shift": "Сдвиг x₀", "refine": "Мелкая сетка", "coarse": "Грубая сетка"}
NAMES.update({"gkr_refine": "ГКР, мелкая сетка", "higher_cfl": "Больший CFL"})
SCHEMES = {"godunov": "Годунов", "gk": "ГК", "gkr": "ГКР"}
SPECS = {
    "sod_star": ("Сод: след на плато", (0.72, 0.96), "p", "Давление", "star_p_span", "Размах p на плато"),
    "low_pressure": ("Торо 2: область низкого давления", (0.35, 0.65), "e", "Внутренняя энергия", "center_e", "e у центра"),
    "fan_step": ("Торо 2: ступенька в веере", (0.02, 0.47), "e", "Внутренняя энергия", "TV_density", "TV плотности"),
    "tail_3": ("Торо 3: след за веером", (0.25, 0.76), "u", "Скорость", "star_p_span", "Размах p на плато"),
    "tail_4": ("Торо 4: след за веером", (0.28, 0.75), "u", "Скорость", "star_p_span", "Размах p на плато"),
    "slow_shock": ("Торо 5: след медленного удара", (0.50, 0.76), "p", "Давление", "TV_density", "TV плотности"),
    "entropy_high": ("ГК: возмущение при CFL 0,9", (0, 1), "u", "Скорость", "max_abs_u_minus_one", "max |u − 1|"),
    "entropy_peak": ("ГКР: сглаживание экстремумов", (0, 1), "rho", "Плотность", "TV_density", "TV плотности"),
}


def read(name):
    with (DATA / name).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def number(row, field):
    return float(row[field]) if row[field] else float("nan")


def main():
    if len(sys.argv) > 3:
        raise SystemExit("Применение: plot_part6.py [каталог_данных] [каталог_рисунков]")
    runs = read("runs.csv")
    if len(runs) != 41:
        raise ValueError(f"Ожидался 41 опыт, получено {len(runs)}")
    profiles = defaultdict(list)
    traces = defaultdict(list)
    for row in read("profiles.csv"):
        profiles[row["artifact"], row["variant"]].append(row)
    for row in read("trace.csv"):
        traces[row["artifact"], row["variant"]].append(row)
    FIG.mkdir(parents=True, exist_ok=True)
    for artifact, (title, limits, field, ylabel, metric, metric_label) in SPECS.items():
        series = [r for r in runs if r["artifact"] == artifact]
        fig, axes = plt.subplots(1, 3, figsize=(15, 4), layout="constrained")
        colors = plt.cm.tab10.colors
        for i, run in enumerate(series):
            key = artifact, run["variant"]
            curve, trace = profiles[key], traces[key]
            label = f"{NAMES[run['variant']]} · {SCHEMES[run['scheme']]}, N={run['N']}"
            color = colors[i]
            axes[0].plot([number(p, "x") for p in curve], [number(p, "rho") for p in curve],
                         label=label, color=color, lw=1.2)
            axes[1].plot([number(p, "x") for p in curve], [number(p, field) for p in curve],
                         label=label, color=color, lw=1.2)
            axes[2].plot([number(p, "time") for p in trace], [number(p, metric) for p in trace],
                         label=label, color=color, lw=1.2)
        base = profiles[artifact, "base"]
        axes[0].plot([number(p, "x") for p in base], [number(p, "rho_exact_avg") for p in base],
                     "k--", lw=1.2, label="Точное среднее")
        exact_field = {"p": "p_exact", "u": "u_exact", "e": "e_exact", "rho": "rho_exact_avg"}[field]
        axes[1].plot([number(p, "x") for p in base], [number(p, exact_field) for p in base],
                     "k--", lw=1.2, label="Точное решение")
        for ax, name in zip(axes, ("Плотность", ylabel, metric_label)):
            ax.set(title=name, xlabel="Время t" if ax is axes[2] else "Координата x")
            ax.grid(alpha=0.25)
        axes[0].set_xlim(*limits)
        axes[1].set_xlim(*limits)
        if artifact == "sod_star":
            axes[1].set_xlim(0.75, 0.93)
            axes[1].set_ylim(0.295, 0.315)
        elif artifact == "tail_3":
            axes[1].set_xlim(0.38, 0.7)
            axes[1].set_ylim(19.2, 20.2)
        elif artifact == "tail_4":
            axes[1].set_xlim(0.38, 0.65)
            axes[1].set_ylim(-6.5, -5.8)
        elif artifact == "slow_shock":
            axes[1].set_xlim(0.54, 0.7)
            axes[1].set_ylim(1650, 1730)
        axes[0].legend(fontsize=7)
        fig.suptitle(title)
        fig.savefig(FIG / f"{artifact}.png", dpi=170)
        plt.close(fig)
    print(f"Построено {len(SPECS)} рисунков в {FIG}")


if __name__ == "__main__":
    main()
