"""Certify a dimensionless pointwise constant in the PEC comparison."""

import csv
import sys
from pathlib import Path

from flint import acb, arb, ctx
from pressure_proof import waves


def constant(linked):
    def integrand(z, analytic):
        S, _, E, _ = waves(1, z)
        weight = 1
        if linked:
            C = (
                (1 + z)
                * (1 + (9 + 4 * z * z).sqrt(analytic=analytic))
                / (2 * (1 + z + z * z))
            )
            weight = 1 - 1 / C**2
        return 3 * E * weight / S

    y = acb.integral(integrand, 0, 48, abs_tol=arb("1e-27"), rel_tol=arb("1e-27"))
    if not y.is_finite() or not y.imag.contains(0):
        raise ArithmeticError(y)
    # e/s < 3 exp(-2x), and the integrated cubic tail is
    # at most its initial value for x>=48.
    return (y.real + arb(0, 3 * 48**3 * arb(-96).exp())) / (4 * arb.pi() ** 2)


if __name__ == "__main__":
    ctx.prec = 128
    with (Path(sys.argv[1]) / "bound.csv").open("x") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["bound", "ball"])
        for key in ("magnetic", "linked"):
            v = constant(key == "linked")
            print(key, v)
            writer.writerow([key, v.str(28)])
