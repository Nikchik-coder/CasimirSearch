"""Stationary points, sign transitions and endpoint comparisons on the fixed layer."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from clearance import V
from scipy.optimize import brentq

from casimir_search.em.interiors import spherical

C = 0.75
D = np.cbrt(C**3 + 3 * V / (4 * np.pi))


def score(h, a, q):
    r = np.array([C, D])
    z = spherical(D + h, r, q, a)
    means = 4 * np.pi / V * np.diff(z[:, 1, :] * r**3, axis=-1).ravel()
    return means[:3].sum(), means[0], means[-1]


def study(args):
    h, q = args
    upper = C - h
    if 4 * np.pi * (upper**2 + (D + h) ** 2) > 18:
        raise ValueError(h)
    offset, outer, slope = score(h, upper, q)

    def derivative(a):
        return score(h, a, q)[2]

    grid = np.linspace(0.001, upper, 41)
    values = [derivative(a) for a in grid]
    roots = [
        brentq(derivative, a, b, xtol=1e-10)
        for a, b, x, y in zip(grid, grid[1:], values, values[1:])
        if x * y < 0
    ]
    best, a = min(
        [(outer, 0.0), (offset, upper)] + [(score(h, a, q)[0], a) for a in roots]
    )
    return {
        "h": h,
        "q": q,
        "offset": offset,
        "outer": outer,
        "slope": slope,
        "roots": len(roots),
        "a": a,
        "best": best,
        "gain": 100 * (best / offset - 1),
    }


def crossing(args):
    q, which = args

    def fun(h):
        u, v, g = score(h, C - h, q)
        return u - v if which == "tie" else g

    return {"q": q, "test": which, "h": brentq(fun, 0.10, 0.25, xtol=1e-11)}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ProcessPoolExecutor(8) as pool:
        for name, fn, items in [
            (
                "optimum",
                study,
                [
                    (h, q)
                    for q in (0, 1)
                    for h in (
                        0.35,
                        0.30,
                        0.275,
                        0.27,
                        0.265,
                        0.26,
                        0.25,
                        0.225,
                        0.20,
                        0.195,
                        0.19,
                        0.175,
                        0.15,
                        0.145,
                        0.14,
                        0.135,
                        0.13,
                        0.125,
                        0.1,
                        0.05,
                    )
                ],
            ),
            ("crossings", crossing, [(q, k) for k in ("tie", "slope") for q in (0, 1)]),
        ]:
            rows = list(pool.map(fn, items))
            with (root / (name + ".csv")).open("x") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            print(name, len(rows))
