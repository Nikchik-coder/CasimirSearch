"""Independent FP64 direct density check, inner dipole and large-radius test."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from annulus import H, V, rule, waves

from casimir_search.em.radial_stress import response


def dipole(q, n=160):
    x, w = rule(n, 0, 52)
    s, d, e, f = waves(1, x)
    S, D, E, F = waves(1, q * x)

    def stress(b):
        y = b * np.exp(-2 * (q - 1) * x)
        return (f - y * d) ** 2 + (2 / x**2 - 1) * (e - y * s) ** 2

    return (w @ (x**4 * np.exp(-2 * x) * (2 * stress(F / D) - stress(E / S)))) / (
        8 * np.pi**2
    )


def case(job):
    c, n, m, k, cut = job
    d = np.cbrt(c**3 + 3 * V / (4 * np.pi))
    R = d + H
    a0 = c - H
    area = 4 * np.pi * (a0 * a0 + R * R)
    if area > 18:
        raise ValueError("budget")
    r, w = rule(n, c, d)
    w = w * 4 * np.pi * r * r / V

    def field(a):
        return response(a, R, r, m, k, cut)[:, 0] @ w

    outer = field(a0)[0]
    C3 = w @ [dipole(R / t) / t**7 for t in r]

    def delta(a):
        return field(a)[1:3] if a else np.zeros(2)

    ref = delta(a0)
    out = []
    for a in (
        [a0, 0.399, 0.35, 0.3, 0.2, 0.04, 0.02, 0.01, 0]
        if c == 0.75
        else [a0, a0 / 2, 0]
    ):
        v = delta(a)
        data = field(a) if a else np.zeros(6)
        slope = data[-1]
        if a:
            np.testing.assert_allclose(
                data[:3].sum(), data[3:5].sum(), atol=2e-12, rtol=0
            )
        out.append(
            [
                *job,
                d,
                R,
                area,
                a,
                outer,
                *v,
                outer + v.sum(),
                100 * (v - ref).sum() / (outer + ref.sum()),
                slope,
                C3,
                v.sum() / a**3 if a else "",
            ]
        )
    return out


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ProcessPoolExecutor(5) as pool, (root / "direct.csv").open("x") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            [
                "c",
                "grid",
                "modes",
                "order",
                "cut",
                "d",
                "R",
                "area_max",
                "a",
                "outer",
                "TE",
                "TM",
                "U",
                "gain_pct",
                "dU_da",
                "C3",
                "quotient",
            ]
        )
        for rows in pool.map(
            case,
            [
                (c, *cfg)
                for cfg in [(4, 24, 80, 48), (6, 40, 112, 64), (9, 60, 152, 80)]
                for c in (0.4, 0.5, 0.6, 0.7, 0.75, 0.765)
            ],
        ):
            out.writerows(rows)
            print(rows[0], flush=True)
    with (root / "dipole.csv").open("x") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["q", "r7_C3"])
        for q in (
            1,
            1.05,
            1.1,
            1.15,
            1.2,
            1.25,
            1.3,
            1.35,
            1.4,
            1.45,
            1.46,
            1.5,
            1.6,
            1.8,
            2,
            3,
            6,
            12,
            24,
        ):
            out.writerow([q, dipole(q)])
