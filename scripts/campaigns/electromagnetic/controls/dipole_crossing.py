"""Monotone C3 for a fixed hollow layer. Certify the bisection endpoints."""

import csv
import sys
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from pressure_proof import geometry, integrand
from scipy.optimize import brentq
from scipy.special import roots_legendre
from strong import dipole


def cubic(h):
    c, d, _, V = geometry()
    vals = []
    for r in (c, d):
        f = integrand(1, r, d + h, arb(0), "cubic")
        y = acb.integral(f, 0, 64, abs_tol=arb("1e-23"), rel_tol=arb("1e-23"))
        if not y.is_finite() or not y.imag.contains(0):
            raise ArithmeticError("Cubic interval")
        # Same dipole tail as the fixed-clearance proof, using q>1.
        vals.append((y.real + arb(0, 24 * 66**4 * arb(-128).exp() / r**3)) / r)
    return (vals[1] - vals[0]) / (2 * arb.pi() * V)


def main(dest):
    ctx.prec = 120
    c, d, _, _ = geometry()
    x, w = roots_legendre(12)
    radii = float(c) + (1 + x) * float(d - c) / 2

    def direct(h):
        return w @ [dipole((float(d) + h) / r) / r**5 for r in radii]

    root = brentq(direct, 0.25, 0.30, xtol=1e-14)
    print(root)
    base = int(np.floor(root * 1.0e10))
    with (dest / "dipole_transition.csv").open("x") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["h_times_1e10", "C3"])
        for i in [base, base + 1]:
            y = cubic(arb(i) / 10**10)
            if not (y < 0 if i == base else y > 0):
                raise ArithmeticError(y)
            print(i, y)
            writer.writerow([i, y.str(25)])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
