"""Additional independent controls and wide-profile radial checks."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from device_search import BASE
from laminates import table
from scipy.constants import c, hbar, k
from scipy.optimize import brentq

from casimir_search.em.aluminum import evaporated
from casimir_search.em.bloch import coupled
from casimir_search.em.chamber import NAMES, at, field, integrals, project, roots
from casimir_search.em.radial_medium import medium


def extended(job):
    D, t, _d, q = job
    s = field(D, t, 300, *[(125, 260), (215, 420)][q])
    x = 1 - 20 / D
    r = np.linspace(0, x, 801)
    values = at(s, r)
    rows = []
    for i, name in enumerate(NAMES):
        changes = roots(s[i], x)
        rows.append(
            {
                "nm": D,
                "t": t,
                "q": q,
                "field": name,
                "count": len(changes),
                "first": changes[0] * D / 2 if changes else "",
                "end_nm": x * D / 2,
                "end": values[i, -1],
                "minimum": values[i].min(),
                "maximum": values[i].max(),
            }
        )
    return rows


def independent(job):
    D, t, T, kind = job
    L = D * 1e-9
    f = hbar * c / L**4
    bath = np.pi**2 / 15 * (k * T * L / (hbar * c)) ** 4
    m = "Al" if kind == "Al" else evaporated(t, 72)
    s = field(D, t, T, 42, 90, material=m)

    def calc(r):
        r = np.atleast_1d(r)
        u, a, b = medium(
            0, 0.5, r / L * 1e-9, L, m, 32, 1, 74, temperature=T, film=t * 1e-9
        )[0]
        return f * np.array([u + bath, u + a + 4 * bath / 3, u + b + 4 * bath / 3])

    rows = []
    for j, i in enumerate((2, 5, 6)):
        zero = brentq(lambda r, j=j: calc(r)[j, 0], 0.1, D * 0.34)
        r = roots(s[i], 0.68)[0] * D / 2
        rows.append(
            {
                "nm": D,
                "t": t,
                "T": T,
                "kind": kind,
                "quantity": NAMES[i],
                "zero": zero,
                "series": r,
                "residual": r - zero,
            }
        )
    return rows


def pack(job):
    D, t, T = job
    s = field(D, t, T, 34, 76)
    v = integrals(s, 0.68, 72)
    return [
        dict(nm=D, t=t, T=T, lattice=lattice, gap=gap, **project(D, t, gap, v, lattice))
        for lattice, gap in product(("FCC", "HCP", "BCC"), (20, 35, 50, 75, 100))
    ]


def fixed(job):
    D, t, d = job
    s = field(D, t, 300, 42, 84)
    v = integrals(s, d / D)
    return dict(nm=D, t=t, d=d, mean=v["signed"] / (d / D) ** 3, **project(D, t, 50, v))


def temperature(job):
    D, t, T, kind = job
    mat = "Al" if kind == "Al" else evaporated(t, 56)
    s = field(D, t, T, 28, 66, material=mat)
    stop = min(0.68, 1 - 60 / D)
    v = integrals(s, stop)
    return dict(nm=D, t=t, T=T, kind=kind, center=s[2, 0], **project(D, t, 50, v))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ProcessPoolExecutor(8) as pool:
        table(
            root,
            "wide",
            (
                r
                for pair in pool.map(
                    extended, ((*case, q) for case in BASE for q in (0, 1))
                )
                for r in pair
            ),
        )
        table(
            root,
            "independent",
            (
                r
                for pair in pool.map(
                    independent,
                    [(D, t, 300, "Al") for D, t, d in BASE]
                    + [
                        (366.299, 34.333, 300, "Al"),
                        (415.14, 23.41, 300, "Al"),
                        (366, 37.5, 300, "evap"),
                    ],
                )
                for r in pair
            ),
        )
        table(
            root,
            "packing",
            (
                r
                for pair in pool.map(
                    pack,
                    [(D, t, 300) for D, t, d in BASE]
                    + [(366.3, 34.33, 300), (415.14, 23.41, 300)],
                )
                for r in pair
            ),
        )
        table(
            root,
            "fixed",
            pool.map(
                fixed,
                [
                    (D, t, 140.8)
                    for D in (350, 360, 366, 370, 380)
                    for t in (31, 32, 33, 34, 35, 36, 37)
                ]
                + [(366.3, 34.33, 140.81), (415.14, 23.41, 163.5)],
            ),
        )
        table(
            root,
            "tails",
            pool.map(
                temperature,
                product(
                    [
                        70,
                        80,
                        90,
                        100,
                        150,
                        200,
                        250,
                        300,
                        350,
                        400,
                        450,
                        500,
                        700,
                        1000,
                        2000,
                        3000,
                        5000,
                        10000,
                    ],
                    [22.4, 29.7, 37.5],
                    (4, 300),
                    ("Al", "evap"),
                ),
            ),
        )
    total, e = coupled("FCC", 366, 35, 140.8, 50, 4, 18, 2.1, 4, 20)
    table(
        root,
        "cpu_bloch",
        [
            {
                "pair_TE": total[0, 0],
                "pair_TM": total[0, 1],
                "TE": total[1, 0],
                "TM": total[1, 1],
                "reciprocity": e,
            }
        ],
    )
