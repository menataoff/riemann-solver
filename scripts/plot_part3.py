"""Строит профили у предельного CFL, графики диагностик и таблицы части 3."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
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
    ax.grid(alpha=0.2)
    ax.set(xlabel="x", ylabel="Плотность ρ")


def density_figure(runs, data, scheme, directory):
    for detail in (False, True):
        fig, axes = plt.subplots(2, 2, figsize=(8.6, 8.5), layout="constrained")
        title = "индивидуальные пределы, увеличение" if detail else "общий предел, вся область"
        fig.suptitle(f"{SCHEMES[scheme]} · {title} · N = 400")
        for test, ax in zip(LIMIT_TESTS, axes.flat):
            x, exact, profiles = data[test]
            bounds = ZOOMS[scheme][test - 1] if detail else (0, 1)
            mask = (x >= bounds[0]) & (x <= bounds[1])
            style_axis(ax)
            ax.plot(x[mask], exact[mask], color="black", ls="--", lw=1.1, label="Точное среднее")
            ax.set_xlim(bounds)
            tests = (test,) if detail else LIMIT_TESTS
            limit = max(allowed(runs, 400, scheme, tests), default=None)
            if limit is None:
                ax.set_title(f"Торо {test}: нет допустимого CFL")
                continue
            neighbor = next_cfl(limit)
            if neighbor is None:
                neighbor = CFLS[-2]  # После 1,1 нет значения в переборе.
            for cfl, color in [(limit, BLUE), (neighbor, ORANGE)]:
                row = runs[400, scheme, test, cfl]
                if row["status"] == "ok":
                    ax.plot(x[mask], profiles[scheme, cfl][mask], color=color, lw=1.25,
                            label=f"CFL {label(cfl)}")
                else:
                    ax.text(0.02, 0.04, f"CFL {label(cfl)}: остановка при t={float(row['time']):.4g}",
                            transform=ax.transAxes, fontsize=8)
            ax.set_title(f"Торо {test}")
            if detail or test == 1:
                ax.legend(fontsize=8)
        suffix = "_detail" if detail else ""
        fig.savefig(directory / f"density_{scheme}{suffix}.png", dpi=180, facecolor="white",
                    metadata={"Software": "Matplotlib · scripts/plot_part3.py"})
        plt.close(fig)


def diagnostic_figure(runs, directory):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4), layout="constrained")
    titles = ["Торо 2 · ошибка плотности", "Торо 2 · лишняя вариация", "Торо 5 · лишняя вариация"]
    for ax, title in zip(axes, titles):
        style_axis(ax)
        ax.set_title(title, fontsize=10)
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
            ax.plot(x, values, color=COLORS[scheme], lw=1.25, label=name)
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
    axes[2].legend(fontsize=8)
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
