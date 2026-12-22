"""One-period ripple budget scans, independent Cartesian wall perturbation."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from casimir_search.em.guide_modes import SI, D, periodic
from casimir_search.em.ripple import variation
from casimir_search.em.tunnels import SCALES


def check(scale, eps, target):
    r = periodic(scale, eps, 2)
    u = SI * (100 * (1 - eps) / D) ** 4
    a, b, c = variation(r["Q"], 150, 21)
    a0, b0, c0 = variation(r["Q"], 100, 18)
    field = eps * b * np.cos(np.linspace(-np.pi, np.pi, 8001)) + eps**2 * (
        a + c * np.cos(np.linspace(-2 * np.pi, 2 * np.pi, 8001))
    )
    neg = np.trapezoid(np.maximum(-field, 0)) * scale * D * u / 8000
    return dict(
        **r,
        target=target,
        second=a,
        twice=c,
        wall_linear=b,
        wall_mean=eps**2 * u * a,
        wall_negative=neg,
        wall_ratio=1 + eps**2 * a * u * scale * D / neg,
        cart_error=abs(a - a0),
        linear_error=abs(b - b0),
        twice_error=abs(c - c0),
    )


def trial(pair):
    scale, target = pair
    if not target:
        return check(scale, 0.002, 0.0)

    def f(e):
        return periodic(scale, e, 0)["negative"] - target * 1.001

    eps = brentq(f, 1e-6, 0.03, xtol=1e-11)
    return check(scale, eps, target)


if __name__ == "__main__":
    jobs = [(s, 0) for s in SCALES] + [
        (s, t) for t in (1, 10, 30, 50) for s in np.arange(1.75, 5.51, 0.125)
    ]
    with (
        ProcessPoolExecutor(10) as pool,
        (Path(sys.argv[1]) / "weak.csv").open("x") as f,
    ):
        for i, r in enumerate(pool.map(trial, jobs)):
            if not i:
                writer = csv.DictWriter(f, fieldnames=r, lineterminator="\n")
                writer.writeheader()
            writer.writerow(r)
            f.flush()
            print(
                i,
                r["scale"],
                r["target"],
                r["ratio"],
                r["wall_ratio"],
                r["mean"],
                r["wall_mean"],
            )
