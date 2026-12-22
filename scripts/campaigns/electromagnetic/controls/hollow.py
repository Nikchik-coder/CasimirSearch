"""Fixed volume connected spherical layer, inner wall variation."""

import csv
import sys
from pathlib import Path

import numpy as np
from annulus import H, V, density_coeff, increment, rule


def shell_radii():
    c = 0.4
    return c, np.cbrt(c**3 + 3 * V / (4 * np.pi))


def radial(n):
    c, d = shell_radii()
    r, w = rule(n, c, d)
    return r, w * r * r * (4 * np.pi / V)


def experiment():
    c, d = shell_radii()
    R = d + H
    for n, m, k, cut in [(4, 12, 56, 40), (6, 20, 96, 60), (10, 28, 144, 72)]:
        r, w = radial(n)
        outer = w @ [density_coeff(z / R, m, k, cut) / R**4 for z in r]
        for a in (0.05, 0.04999, 0.0499, 0.049, 0.04, 0.025, 0.01):
            v = increment(a, R, r, m, k, cut) @ w
            yield [n, m, k, cut, c, d, a, R, outer, *v, v.sum(), outer + v.sum()]


if __name__ == "__main__":
    with (Path(sys.argv[1]) / "hollow.csv").open("x") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            [
                "n",
                "modes",
                "order",
                "cutoff",
                "c",
                "d",
                "a",
                "R",
                "outer",
                "TE",
                "TM",
                "delta",
                "offset",
            ]
        )
        out.writerows(experiment())
