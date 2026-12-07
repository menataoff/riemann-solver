"""Строит профили у предельного CFL, графики диагностик и таблицы части 3."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np

from part3_tables import CFLS, LIMIT_TESTS, SCHEMES, allowed, label, next_cfl, read_runs, write_tables


BLUE, ORANGE, INK = "#215d8f", "#ba5219", "#252c30"
COLORS = {"godunov": BLUE, "gk": ORANGE, "gkr": "#187887"}
# На общем профиле плотности мелкие колебания часто сливаются с линией.
# Для каждой схемы увеличиваем участок, по которому можно судить о разнице.
ZOOMS = {
    "godunov": [(0.90, 0.95), (0.075, 0.20), (0.71, 0.80), (0.22, 0.315)],
    "gk": [(0.482, 0.555), (0.075, 0.20), (0.34, 0.48), (0.51, 0.65)],
    "gkr": [(0.90, 0.95), (0.075, 0.20), (0.64, 0.732), (0.29, 0.36)],
}


def read_profiles(directory: Path, test: int, runs: dict):
    with (directory / f"rho_toro_{test}.csv").open(encoding="utf-8", newline="") as file:
        reader = csv.reader(file)
        x = np.array(next(reader)[3:], dtype=float)
        scheme, _, time, *values = next(reader)
        target_time = float(runs[400, "godunov", test, CFLS[0]]["t_out"])
        if scheme != "exact" or len(values) != len(x) or len(x) != 400 or float(time) != target_time:
            raise ValueError(f"Торо {test}: неверная сетка или время точного профиля")
        exact = np.array(values, dtype=float)
        profiles = {}
        for scheme, cfl, time, *values in reader:
            cfl = float(cfl)
            row = runs[400, scheme, test, cfl]
            if len(values) != len(x) or float(time) != float(row["time"]):
                raise ValueError(f"Торо {test}, {scheme}, {cfl}: профиль не соответствует диагностике")
            # У остановившегося расчёта последний принятый слой относится к другому времени.
            if row["status"] == "ok":
                profiles[scheme, cfl] = np.array(values, dtype=float)
    return x, exact, profiles


def style_axis(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8, length=3)
    ax.grid(axis="y", alpha=0.20)
    fmt = FuncFormatter(lambda value, _: label(value))
    ax.xaxis.set_major_formatter(fmt)
    ax.yaxis.set_major_formatter(fmt)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))


def density_figure(runs, data, scheme, directory):
    fig, axes = plt.subplots(4, 2, figsize=(8.6, 8.5))
    fig.subplots_adjust(left=0.084, right=0.975, top=0.835, bottom=0.07, wspace=0.25, hspace=0.63)
    fig.suptitle(f"{SCHEMES[scheme]} · плотность при предельном CFL · N = 400",
                 y=0.988, fontsize=14)
    handles = [Line2D([], [], color=INK, lw=1.2, label="Точное среднее"),
               Line2D([], [], color=BLUE, lw=1.6, label="Предельное CFL"),
               Line2D([], [], color=ORANGE, lw=1.5, ls="--", label="Соседнее CFL")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.949), ncol=3, frameon=False)
    fig.text(0.084, 0.882, "Общий предел тестов 1–4 · вся область", fontsize=10)
    fig.text(0.58, 0.882, "Предел каждого теста · увеличение", fontsize=10)
    for test, (left, right) in zip(LIMIT_TESTS, axes):
        x, exact, profiles = data[test]
        for ax, tests, bounds in [(left, LIMIT_TESTS, (0, 1)), (right, (test,), ZOOMS[scheme][test - 1])]:
            mask = (x >= bounds[0]) & (x <= bounds[1])
            style_axis(ax)
            ax.plot(x[mask], exact[mask], color=INK, lw=1.15, zorder=4)
            ax.set_xlim(bounds)
            ax.set_ylabel("ρ", rotation=0, labelpad=5)
            if ax is right:
                ax.set_facecolor("#f6f8fa")
            limit = max(allowed(runs, 400, scheme, tests), default=None)
            if limit is None:
                ax.set_title(f"Торо {test} · ни один CFL не прошёл", loc="left", fontsize=10)
                continue
            neighbor = next_cfl(limit)
            at_top = neighbor is None
            if at_top:
                neighbor = CFLS[-2]  # За 1,1 перебор заканчивается. Для сравнения показываем 1,0.
            for cfl, color, line in [(limit, BLUE, "-"), (neighbor, ORANGE, "--")]:
                row = runs[400, scheme, test, cfl]
                if row["status"] == "ok":
                    ax.plot(x[mask], profiles[scheme, cfl][mask], color=color, ls=line, lw=1.55,
                            marker="." if ax is right else None, ms=2.8)
                else:
                    ax.text(0.02, 0.06, f"CFL {label(cfl)}: остановка при t = {float(row['time']):.4g}",
                            transform=ax.transAxes, fontsize=8)
            suffix = " · верх перебора" if at_top else ""
            ax.set_title(f"Торо {test}    CFL {label(limit)} и {label(neighbor)}{suffix}",
                         loc="left", fontsize=9.6, pad=3)
        if test == 4:
            left.set_xlabel("x")
            right.set_xlabel("x")
    fig.savefig(directory / f"density_{scheme}.png", dpi=180, facecolor="white",
                metadata={"Software": "Matplotlib · scripts/plot_part3.py"})
    plt.close(fig)


def diagnostic_figure(runs, directory):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4))
    fig.subplots_adjust(left=0.065, right=0.986, bottom=0.17, top=0.73, wspace=0.35)
    titles = ["Торо 2 · ошибка плотности", "Торо 2 · лишняя вариация", "Торо 5 · лишняя вариация"]
    for ax, title in zip(axes, titles):
        style_axis(ax)
        ax.set_title(title, fontsize=10, loc="left")
        ax.set_xlabel("CFL", fontsize=9)
        ax.set_xlim(0.28, 1.12)
        ax.set_xticks([0.3, 0.5, 0.7, 0.9, 1.1])
    for scheme, name in SCHEMES.items():
        for ax, test, quantity in zip(axes, (2, 2, 5), ("density_L1", "TV_excess", "TV_excess")):
            if test == 2 and scheme == "gk":
                continue  # Вопрос 3.4.3 сравнивает Годунова и ГКР.
            rows = [runs[400, scheme, test, cfl] for cfl in CFLS]
            values = [float(r[quantity]) if quantity == "density_L1"
                      else 100 * float(r[quantity]) / float(r["TV_exact"]) for r in rows if r["status"] == "ok"]
            x = [float(r["cfl"]) for r in rows if r["status"] == "ok"]
            ax.plot(x, values, color=COLORS[scheme], marker={"godunov": "o", "gk": "s", "gkr": "^"}[scheme],
                    lw=1.55, ms=3.6, label=name)
    axes[0].set_ylabel("ε", rotation=0, labelpad=8)
    axes[1].set_ylabel("% от точной TV", fontsize=8)
    axes[1].axhline(2, ls=":", lw=1, color=INK)
    axes[1].set_ylim(0, 2.2)
    axes[1].set_yticks([0, 0.5, 1, 1.5, 2])
    # Значения теста 5 отличаются на три порядка. Геометрическая шкала
    # оставляет видимыми и след медленного удара, и рост вариации при CFL = 1,1.
    axes[2].set_yscale("log")
    axes[2].set_yticks([0.5, 2, 10, 50, 250], labels=["0,5", "2", "10", "50", "250"])
    axes[2].set_ylabel("% от точной TV · лог.", fontsize=8)
    handles, labels = axes[2].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.99))
    fig.text(0.065, 0.895, "N = 400", fontsize=9, color=INK)
    fig.savefig(directory / "diagnostics.png", dpi=180, facecolor="white",
                metadata={"Software": "Matplotlib · scripts/plot_part3.py"})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("output/hw15a_part3"))
    parser.add_argument("--figure-dir", type=Path, default=Path("docs/figures/hw15a_part3"))
    args = parser.parse_args()
    runs = read_runs(args.data_dir / "runs.csv")
    data = {t: read_profiles(args.data_dir, t, runs) for t in LIMIT_TESTS}
    args.figure_dir.mkdir(parents=True, exist_ok=True)
    for scheme in SCHEMES:
        density_figure(runs, data, scheme, args.figure_dir)
    diagnostic_figure(runs, args.figure_dir)
    write_tables(runs, args.data_dir)
    print(f"Графики в {args.figure_dir}, таблицы и пределы CFL в {args.data_dir}")


if __name__ == "__main__":
    main()
