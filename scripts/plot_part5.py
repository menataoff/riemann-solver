"""Время до заданной точности и сравнение ГК с ГКР на одинаковых сетках."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


DATA = Path("output/hw15a_part5")
FIG = Path("docs/figures/hw15a_part5")
SCHEMES = {"godunov": "Годунов", "gk": "ГК", "gkr": "ГКР"}
SIZES = (100, 200, 400, 800, 1600, 3200)
TARGETS = {"sod": (0.01, 0.003, 0.002, 0.001, 0.0005),
           "entropy": (0.01, 0.003, 0.001, 0.0001, 0.00001)}


def read(path):
    with path.open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def write(name, rows):
    with (DATA / name).open("w", encoding="utf-8", newline="") as file:
        out = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def summarize():
    groups = defaultdict(list)
    for r in read(DATA / "timings.csv"):
        groups[r["case"], r["scheme"], int(r["N"])].append(r)
    expected = {(case, s, n) for case in TARGETS for s in SCHEMES for n in SIZES}
    if set(groups) != expected:
        raise ValueError("Неполный набор измерений")
    result = []
    for (case, scheme, n), runs in groups.items():
        first = runs[0]
        if sorted(int(r["repeat"]) for r in runs) != [1, 2, 3]:
            raise ValueError(f"Отсутствует повтор для {case}, {scheme}, {n}")
        if any(r[k] != first[k] for r in runs for k in ("error", "steps", "time", "reason", "cfl")):
            raise ValueError("Повторы дали разные численные результаты")
        times = [float(r["seconds"]) for r in runs]
        result.append(dict(case=case, scheme=scheme, N=n, cfl=float(first["cfl"]),
                           steps=int(first["steps"]), error=float(first["error"]) if first["error"] else None,
                           median_s=median(times), min_s=min(times), max_s=max(times)))
    return result


def compare_targets(summary):
    # Среди реально измеренных сеток выбираем самый быстрый расчёт,
    # достигший порога. Пустая ячейка означает, что такой сетки в серии нет.
    rows = []
    for case, targets in TARGETS.items():
        for target in targets:
            for scheme in SCHEMES:
                eligible = [r for r in summary if r["case"] == case and r["scheme"] == scheme
                            and r["error"] is not None and r["error"] <= target]
                best = min(eligible, key=lambda r: r["median_s"], default={})
                rows.append(dict(case=case, target=target, scheme=scheme, N=best.get("N"),
                                 error=best.get("error"), seconds=best.get("median_s")))
    return rows


def compare_toro():
    # Часть 4 уже содержит оба решения при CFL = 0,45 на одних и тех же
    # пяти сетках. Используем исходные ошибки до округления для отчёта.
    errors = {(int(r["test"]), int(r["N"]), r["scheme"]): float(r["error"])
              for r in read(Path("output/hw15a_part4/toro.csv")) if float(r["cfl"]) == 0.45}
    rows = []
    for test in range(1, 6):
        for n in SIZES[:-1]:
            gk, gkr = errors[test, n, "gk"], errors[test, n, "gkr"]
            rows.append(dict(test=test, N=n, error_gk=gk, error_gkr=gkr, ratio=gk/gkr))
    return rows


def main():
    summary = summarize()
    write("summary.csv", summary)
    write("targets.csv", compare_targets(summary))
    write("toro_equal_cfl.csv", compare_toro())
    FIG.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), layout="constrained")
    for ax, (case, title) in zip(axes, (("sod", "Разрыв · задача Сода"), ("entropy", "Гладкая энтропийная волна"))):
        for (scheme, name), color, marker in zip(SCHEMES.items(), ("#225f91", "#bc591e", "#14786b"), "os^"):
            series = sorted((r for r in summary if r["case"] == case and r["scheme"] == scheme
                             and r["error"] is not None), key=lambda r: r["N"])
            x = [r["median_s"] for r in series]
            spread = [[r["median_s"] - r["min_s"] for r in series],
                      [r["max_s"] - r["median_s"] for r in series]]
            if series:
                cfl = f"{series[0]['cfl']:g}".replace(".", ",")
                ax.errorbar(x, [r["error"] for r in series], xerr=spread, color=color, marker=marker,
                            markersize=4, capsize=2, label=f"{name} · CFL {cfl}")
        ax.set(xscale="log", yscale="log", xlabel="Время счёта, с", ylabel="Ошибка плотности ε", title=title)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=9)
    fig.savefig(FIG / "error_time.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
