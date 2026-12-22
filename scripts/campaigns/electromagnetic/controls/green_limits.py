"""Inner dipole sign transition, equivalent subtractions and local plate limit."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from pressure_proof import waves
from scipy.optimize import brentq
from strong import dipole

from casimir_search.em.radial_stress import response


def point_dipole(q):
    """Enclose 8 pi² r^7 times the point density cubic coefficient."""
    if not q >= 1:
        raise ValueError("Probe outside cavity")

    def f(x, analytic):
        s, d, e, g = waves(1, x)
        S, D, E, F = waves(1, q * x)

        def density(y):
            return (g + y * d) ** 2 + (2 - x * x) * (e - y * s) ** 2

        return 2 * density(-F / D / q**3) - density(E / S / q**3)

    y = acb.integral(f, 0, 52, abs_tol=arb("1e-21"), rel_tol=arb("1e-21"))
    if not y.is_finite() or not y.imag.contains(0):
        raise ArithmeticError("Integral failed")
    return y.real + arb(0, 24 * 54**4 * arb(-104).exp())


def compare(job):
    a, R, r, m, n, cut = job
    h = 1e-5
    vals = response(a, R, np.array([r - h, r, r + h]), m, n, cut)
    forward = vals[:3].sum(0)
    reverse = vals[3:5].sum(0)
    err = np.max(abs(forward - reverse))
    stress = forward[:, 1]
    equation = (forward[1, 2] - forward[1, 0]) / (2 * h) + 2 * (
        stress[1] - stress[2]
    ) / r
    one, other = vals[[0, 3], 0, 1]
    if err > 1e-10 or abs(equation) > 1e-6:
        raise ArithmeticError(job, err, equation)
    return [
        *job,
        *stress,
        one,
        other,
        2 * other - stress[0],
        2 * one - stress[0],
        err,
        equation,
    ]


if __name__ == "__main__":
    root = Path(sys.argv[1])
    ctx.prec = 112
    j = int(1e9 * brentq(dipole, 1, 2))
    with (root / "crossing.csv").open("x") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["q_billionths", "integral"])
        for i in [j, j + 1]:
            x = point_dipole(arb(i) / 10**9)
            if not (x < 0 if i == j else x > 0):
                raise ArithmeticError(i, x)
            out.writerow([i, x.str(23)])
    with ProcessPoolExecutor(4) as pool, (root / "limits.csv").open("x") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            [
                "a",
                "R",
                "r",
                "modes",
                "order",
                "cut",
                "rho",
                "pr",
                "pt",
                "outer",
                "inner",
                "printed48",
                "printed50",
                "reverse_error",
                "conservation_fd",
            ]
        )
        jobs = [
            (a, 1.1038004284314484, 0.752, 70, 144, 72)
            for a in [0.4, 0.04, 0.004, 0.0004]
        ]
        jobs.extend((0.4, R, 0.752, 70, 144, 72) for R in [2, 4, 8, 16])
        jobs.extend(
            (a, a + 1, a + 0.5, 24 * (a + 1), n, 44)
            for a in [2, 8, 32, 128]
            for n in [120, 192]
        )
        out.writerows(pool.map(compare, jobs))
