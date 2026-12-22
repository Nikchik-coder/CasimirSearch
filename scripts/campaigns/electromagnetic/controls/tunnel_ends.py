"""Independent periodic prediction and volume check of the two ends of a PEC ripple train."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from casimir_search.em.guide_modes import SI, D, periodic
from casimir_search.em.passage import Section, solve
from casimir_search.em.ripple import variation
from casimir_search.em.tunnels import bore, split

PITCH = 125.0


def verify(job):
    eps, q = job
    a = periodic(PITCH / D, eps, q)
    shift, k, j = variation(a["Q"], (90, 130, 180)[q], 21)
    unit = SI * (100 * (1 - eps) / D) ** 4
    x = np.linspace(-0.5, 0.5, 8193)
    y = (
        eps * k * np.cos(2 * np.pi * x) + eps**2 * (shift + j * np.cos(4 * np.pi * x))
    ) * unit
    neg = PITCH * np.trapezoid(np.maximum(-y, 0), x)
    return dict(
        **a, wall_negative=neg, wall_positive=neg + PITCH * shift * unit * eps**2
    )


def ends(job):
    eps, q = job
    dr, sub, n, m = [(6, 4, 19, 24), (4, 7, 23, 36), (3, 11, 29, 52)][q]
    a = D * 1.04 / 0.98
    grid = np.r_[
        np.linspace(0, 40, round(40 / dr) + 1),
        np.linspace(40, a, sub + 1)[1:],
        np.linspace(a, 215, round((215 - a) / dr) + 1)[1:],
    ]
    while grid[-1] < 2400:
        grid = np.r_[grid, grid[-1] + dr + 0.4 * (grid[-1] - 215)]
    u = np.linspace(0, 1, m + 1)
    r = bore(f"ripple_1_{eps}", (u[1:] + u[:-1]) / 2)
    x = np.geomspace(0.25, 8000, 100)
    z = np.r_[-x[::-1] - 250, np.linspace(-250, 250, m * 4 + 1), x + 250]
    f, t = solve(
        Section(grid, 1),
        (PITCH * np.diff(u), r, np.full_like(r, 215)),
        n,
        23,
        4,
        metal="PEC",
        outside=x,
    )
    f = f[:, 0, 0]
    metrics = split(z, f, 500, t[:, 0])
    # Independent estimate of the two exterior end corrections. Treat the
    # two inner periods as bulk and extrapolate only the number of copies.
    mask = abs(z) <= 125
    b = split(z[mask], f[mask], 250)
    return dict(
        eps=eps,
        q=q,
        **metrics,
        bulk_negative=b["negative"] / 2,
        bulk_positive=b["positive"] / 2,
        projected_negative=metrics["negative"] + 14 * b["negative"],
        projected_positive=metrics["positive"] + 14 * b["positive"],
    )


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as pool:
        for name, task, amplitudes in [
            ("pitch", verify, (0.0002685791502314169, 0.002, 0.02)),
            ("ends", ends, (0, 0.02)),
        ]:
            jobs = product(amplitudes, range(3))
            with (Path(sys.argv[1]) / (name + ".csv")).open("x") as f:
                for i, row in enumerate(pool.map(task, jobs)):
                    if not i:
                        w = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                        w.writeheader()
                    w.writerow(row)
                    f.flush()
                    print(name, i, row["negative"], row["positive"])
