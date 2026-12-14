"""Контроль ГК на энтропийной волне при точно фиксированных u = p = 1."""

import csv
from pathlib import Path

import numpy as np


def write_control(directory: Path):
    # На чистом контакте поток массы равен u * ρ слева. Это позволяет отдельно
    # проверить перенос плотности без акустических возмущений полной системы.
    with (directory / "advection_control.csv").open("w", newline="", encoding="utf-8") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(["N", "cfl", "error", "max_transport_courant", "taylor_L1"])
        for n in (25, 50, 100, 200, 400, 800, 1600):
            x = (np.arange(n) + 0.5) / n
            initial = 1 + 0.2 * np.sinc(1/n) * np.sin(2*np.pi*x)
            for cfl in (0.3, 0.5, 0.9):
                rho = initial.copy()
                time = sum_dt2 = max_c = 0.0
                while time < 1:
                    # Шаг по газодинамической скорости, как в C++.
                    speed = 1 + np.sqrt(1.4 / rho.min())
                    dt = min(cfl / (n * speed), 1 - time)
                    back = rho - np.roll(rho, 1)
                    forward = np.roll(rho, -1) - rho
                    slope = np.where(back * forward > 0,
                                     np.sign(back) * np.minimum(abs(back), abs(forward)), 0.0)
                    flux = rho + slope/2
                    rho -= dt*n*(flux - np.roll(flux, 1))
                    time += dt
                    sum_dt2 += dt*dt
                    max_c = max(max_c, dt*n)
                # Интеграл |ρ''| для этой синусоиды равен 1,6π. Ведущий член
                # одношаговой ошибки ГК равен -dt² ρ''/2 при скорости u = 1.
                out.writerow([n, cfl, np.mean(abs(rho-initial)), max_c, 0.8*np.pi*sum_dt2])
