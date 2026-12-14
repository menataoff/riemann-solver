"""Таблицы перебора и допустимые числа Куранта по пп. 3.1–3.3."""

import csv
from pathlib import Path


CFLS = (0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1)
GRIDS = (200, 400, 800)
SCHEMES = {"godunov": "Годунов", "gk": "ГК", "gkr": "ГКР"}
LIMIT_TESTS = (1, 2, 3, 4)


def tests_on_grid(n: int) -> range:
    return range(1, 6 if n == 400 else 5)


def read_runs(path: Path) -> dict:
    # Ключ однозначно задаёт опыт. Пропущенная строка при прерванном экспорте
    # и настоящий останов расчёта имеют разный смысл: у второго есть строка и причина.
    runs = {}
    with path.open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            key = int(row["N"]), row["scheme"], int(row["test"]), float(row["cfl"])
            if key in runs or row["status"] not in ("ok", "stopped"):
                raise ValueError(f"{path}: повтор параметров или неизвестный исход {key}")
            runs[key] = row
    expected = {(n, scheme, test, cfl) for n in GRIDS for scheme in SCHEMES
                for test in tests_on_grid(n) for cfl in CFLS}
    if runs.keys() != expected:
        raise ValueError(f"{path}: набор расчётов отличается от задания ({len(runs)} строк)")
    return runs


def passes(row: dict) -> bool:
    # Знак TV+ важен: отрицательная разность при размазанном пике проходит критерий.
    return row["status"] == "ok" and float(row["TV_excess"]) <= 0.02 * float(row["TV_exact"])


def allowed(runs: dict, n: int, scheme: str, tests: tuple[int, ...]) -> list[float]:
    # Общий CFL должен пройти на каждом из четырёх тестов при одном и том же значении.
    return [cfl for cfl in CFLS if all(passes(runs[n, scheme, test, cfl]) for test in tests)]


def next_cfl(value: float | None) -> float | None:
    if value is None:
        return None
    return next((cfl for cfl in CFLS if cfl > value), None)


def label(value: float) -> str:
    return f"{value:g}".replace(".", ",")


def table_cell(row: dict) -> str:
    if row["status"] == "stopped":
        return f"Р (шаг {int(row['steps']) + 1}, замен {row['replacements']})"
    values = f"{float(row['density_L1']):.5g} / {float(row['TV_excess']):+.5g} / {row['replacements']}"
    mark = " †" if int(row["test"]) in LIMIT_TESTS and not passes(row) else ""
    return values.replace(".", ",") + mark


def write_tables(runs: dict, directory: Path) -> None:
    with (directory / "limits.csv").open("w", encoding="utf-8", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(["N", "scheme", "tests", "cfl_max", "next_cfl", "accepted_cfl"])
        for n in GRIDS:
            for scheme in SCHEMES:
                for group in [(test,) for test in LIMIT_TESTS] + [LIMIT_TESTS]:
                    values = allowed(runs, n, scheme, group)
                    largest = max(values, default=None)
                    out.writerow([n, scheme, "-".join(map(str, group)), largest, next_cfl(largest),
                                  " ".join(f"{cfl:g}" for cfl in values)])

    text = ["# Часть 3. Результаты всех 468 расчётов", "",
            "В ячейке указаны ошибка плотности ε, знаковая лишняя вариация TV⁺ и число замен. "
            "Знак † означает превышение 2% точной вариации. Р обозначает разрушение. "
            "В скобках указаны номер неудавшегося шага и число замен к этому моменту. "
            "Тест 5 рассматривается отдельно. Критерий проверяется до округления чисел.", ""]
    for n in (400, 200, 800):
        for scheme, name in SCHEMES.items():
            text.extend([f"## {name}, N = {n}", ""])
            # Делим 12 столбцов пополам, чтобы таблицы читались на обычном экране.
            for columns in (CFLS[:6], CFLS[6:]):
                text.append("| Тест / CFL | " + " | ".join(map(label, columns)) + " |")
                text.append("| --- |" + " ---: |" * len(columns))
                for test in tests_on_grid(n):
                    cells = [table_cell(runs[n, scheme, test, cfl]) for cfl in columns]
                    text.append(f"| Торо {test} | " + " | ".join(cells) + " |")
                text.append("")
    # Сохранённая таблица использует CRLF; явная запись этих переводов строк
    # даёт одинаковый файл после запуска в WSL и в Windows.
    with (directory / "tables.md").open("w", encoding="utf-8", newline="") as file:
        file.write("\r\n".join(text))
