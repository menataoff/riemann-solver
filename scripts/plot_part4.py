"""Ошибки средних плотностей, порядки по двум сеткам и профили части 4."""

import csv
from math import log2
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from part4_advection import write_control


DATA = Path("output/hw15a_part4")
FIG = Path("docs/figures/hw15a_part4")
SCHEMES = {"godunov": "Годунов", "gk": "ГК", "gkr": "ГКР"}
COLORS = ("#245f91", "#bb591f", "#15796c")
MARKS = ("o", "s", "^")


def read_csv(name):
    with (DATA / name).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def orders(rows, sizes):
    groups = {}
    for row in rows:
        key = int(row.get("test", 0)), row["scheme"], float(row["cfl"])
        groups.setdefault(key, []).append(row)
    for key, series in groups.items():
        series.sort(key=lambda r: int(r["N"]))
        if [int(r["N"]) for r in series] != sizes:
            raise ValueError(f"Неполный набор сеток {key}")
        for i, row in enumerate(series):
            # Порядок относится к паре N → 2N. На последней сетке пары нет.
            row["p_N"] = ""
            if i + 1 < len(series) and row["error"] and series[i + 1]["error"]:
                row["p_N"] = log2(float(row["error"]) / float(series[i + 1]["error"]))
    return groups


def line(ax, series, label, index):
    n = np.array([int(r["N"]) for r in series])
    e = np.array([float(r["error"]) if r["error"] else np.nan for r in series])
    ax.loglog(n, e, marker=MARKS[index], color=COLORS[index], ms=4, label=label)


def guides(ax, sizes, anchor):
    # Нормировка вспомогательных прямых произвольна. Сравниваем только наклон.
    n = np.array([sizes[0], sizes[-1]])
    for power, style in ((1, "--"), (2, ":")):
        ax.loglog(n, anchor * (n / n[0])**(-power), color="#59636c", ls=style,
                  lw=1.1, label=f"Наклон −{power}")
    ax.set_xticks(sizes, [str(n) for n in sizes], fontsize=8)
    ax.set_xlabel("Число ячеек N")
    ax.grid(which="major", alpha=0.22)
    ax.spines[["top", "right"]].set_visible(False)


def save(fig, name):
    fig.savefig(FIG / name, dpi=170, bbox_inches="tight")
    plt.close(fig)


def main():
    FIG.mkdir(parents=True, exist_ok=True)
    write_control(DATA)
    sizes = [100, 200, 400, 800, 1600]
    smooth_sizes = [25, 50] + sizes
    toro = orders(read_csv("toro.csv"), sizes)
    smooth = orders(read_csv("entropy.csv"), smooth_sizes)
    expected = {(t, s, c) for t in range(1, 6) for s in SCHEMES
                for c in ((0.3, 0.45) if s == "gk" else (0.45, 0.9))}
    if set(toro) != expected or set(smooth) != {(0,s,c) for s in SCHEMES for c in (0.3,0.5,0.9)}:
        raise ValueError("Исходные серии расчётов неполны")

    with (DATA / "orders.csv").open("w", encoding="utf-8", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(["case", "scheme", "cfl", "N", "error", "p_N"])
        for groups in (toro, smooth):
            for (test, scheme, cfl), series in groups.items():
                for r in series:
                    out.writerow([f"toro_{test}" if test else "entropy", scheme, cfl, r["N"], r["error"], r["p_N"]])

    for test in range(1, 6):
        fig, axes = plt.subplots(1, 2, sharey=True, figsize=(9, 3.7), layout="constrained")
        anchor = float(toro[test, "godunov", 0.45][0]["error"])
        for ax, common in zip(axes, (True, False)):
            for idx, (scheme, name) in enumerate(SCHEMES.items()):
                cfl = 0.45 if common else (0.3 if scheme == "gk" else 0.9)
                line(ax, toro[test, scheme, cfl], f"{name} · {cfl:g}", idx)
            guides(ax, sizes, anchor)
            ax.legend(fontsize=8, loc="lower left")
        axes[0].set_ylabel("Ошибка плотности ε")
        fig.suptitle(f"Торо {test} · сходимость по плотности")
        save(fig, f"toro_{test}.png")

    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(11, 3.8), layout="constrained")
    for ax, (scheme, name) in zip(axes, SCHEMES.items()):
        for i, cfl in enumerate((0.3, 0.5, 0.9)):
            line(ax, smooth[0, scheme, cfl], f"CFL {cfl:g}", i)
        guides(ax, smooth_sizes, float(smooth[0, scheme, 0.5][0]["error"]))
        ax.set_title(name)
        ax.legend(fontsize=7)
    axes[0].set_ylabel("Ошибка плотности ε")
    fig.suptitle("Энтропийная волна после одного периода")
    save(fig, "entropy.png")

    rows = read_csv("entropy_profiles.csv")
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(8.5, 5), layout="constrained")
    for i, scheme in enumerate(SCHEMES):
        series = [r for r in rows if r["scheme"] == scheme and float(r["cfl"]) == 0.9]
        x, rho, ref = np.array([[float(r[k]) for k in ("x", "rho", "exact")] for r in series]).T
        if i == 0:
            axes[0].plot(x, ref, color="black", ls=":", lw=2, label="Точное среднее")
        axes[0].plot(x, rho, color=COLORS[i], lw=1.25, label=SCHEMES[scheme])
    for i, cfl in enumerate((0.3, 0.5, 0.9)):
        series = [r for r in rows if r["scheme"] == "gkr" and float(r["cfl"]) == cfl]
        axes[1].plot([float(r["x"]) for r in series], [float(r["rho"])-float(r["exact"]) for r in series],
                     color=COLORS[i], label=f"CFL {cfl:g}")
    for ax in axes:
        ax.grid(alpha=0.2)
        ax.legend(ncol=4, fontsize=8)
    axes[0].set_ylabel("Плотность при CFL = 0,9")
    axes[1].set_ylabel("Ошибка ГКР со знаком")
    axes[1].set_xlabel("x")
    fig.suptitle("Профиль и ошибка после одного периода · N = 200")
    save(fig, "entropy_profile.png")


if __name__ == "__main__":
    main()
