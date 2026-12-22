"""Interior and nested PEC spheres, imaginary wavenumber in inverse L."""

import csv
import sys
from pathlib import Path

import numpy as np
from scipy.special import ive, kve
from sphere_reference import density_coeff, rule

PI = np.pi
H = 0.35
V = 0.027


def waves(l, x):
    """s exp(-x), s' exp(-x), e exp(x), e' exp(x)."""
    nu = l + 0.5
    i, k = np.sqrt(PI * x / 2), np.sqrt(2 * x / PI)
    s, e = i * ive(nu, x), k * kve(nu, x)
    return (
        s,
        (l + 1) * s / x + i * ive(nu + 1, x),
        e,
        (l + 1) * e / x - k * kve(nu + 1, x),
    )


def increment(a, R, r, modes, order, cutoff):
    """Add inner radius a to existing outer R at probe radius r.

    Eq. 14.49–50, arXiv:0708.1187, with the sign fixed by the exterior
    single-wall limit (14.42) and the radial Green function jump.
    """
    if not 0 < a < np.min(r) <= np.max(r) < R:
        raise ValueError("Invalid nested radii")
    x, w = rule(order, 0, cutoff)
    x, w = x[:, None], w[:, None]
    y = x * np.atleast_1d(r)
    result = np.zeros((2, y.shape[1]))
    for l in range(1, modes + 1):
        sa, da, ea, fa = waves(l, a * x)
        sb, db, eb, fb = waves(l, R * x)
        s, d, e, f = waves(l, y)
        for pol, (alpha, beta) in enumerate(((sa / ea, eb / sb), (da / fa, fb / db))):
            q = beta * np.exp(2 * (y - x * R))
            F = (f - q * d) ** 2 + (l * (l + 1) / y**2 - 1) * (e - q * s) ** 2
            weight = (
                alpha
                * np.exp(2 * (x * a - y))
                / (1 - alpha * beta * np.exp(2 * x * (a - R)))
            )
            result[pol] -= (
                (2 * l + 1) / (8 * PI**2 * r**2) * np.sum(w * x * weight * F, axis=0)
            )
    return result


def concentric(n, modes, order, cutoff):
    b = (3 * V / (4 * PI)) ** (1 / 3)
    R = b + H
    t, w = rule(n, 0, 1)

    def rho(r, outer):
        return density_coeff(r / outer, modes, order, cutoff) / outer**4

    def mean(outer):
        return 3 * np.dot(w * t * t, [rho(b * u, outer) for u in t])

    u = mean(R)
    boundary = rho(b, R)
    slope = (-u - 3 * boundary) / R
    yield [
        n,
        modes,
        order,
        cutoff,
        b,
        R,
        u,
        boundary,
        slope,
        slope / (4 * PI * R**2),
        *[(mean(R + d) - u) / d for d in (1e-3, 1e-4, 1e-5, 1e-6)],
    ]


def layers(a, R, share, n):
    """Two disconnected target layers whose h-offsets overlap. Volume fraction in outer layer is share."""
    c, d = a + H, R - H
    v = 3 * V / (4 * PI)
    r1, r2 = np.cbrt(c**3 + (1 - share) * v), np.cbrt(d**3 - share * v)
    if not c < r1 < r2 < d or r2 - r1 >= 2 * H or 4 * PI * (a * a + R * R) > 18:
        raise ValueError("Invalid layers")
    q = np.hstack([rule(n, c, r1), rule(n, r2, d)])
    return q[0], q[1] * q[0] ** 2 * 4 * PI / V, (c, r1, r2, d)


def cases(n, m, k, cut):
    for a in (0.01, 0.03, 0.06, 0.1, 0.15, 0.2):
        for R in (0.95, 1.08, 1.17):
            for share in (0.1, 0.01):
                r, w, edges = layers(a, R, share, n)
                np.testing.assert_allclose(w.sum(), 1, atol=2e-12)
                val = increment(a, R, r, m, k, cut) @ w
                costs = [
                    (increment(a - d, R, r, m, k, cut) @ w - val).sum() / d
                    for d in (1e-3, 1e-4, 1e-5)
                ]
                outer = w @ [density_coeff(z / R, m, k, cut) * R**-4 for z in r]
                yield [
                    n,
                    m,
                    k,
                    cut,
                    a,
                    R,
                    share,
                    *edges,
                    outer,
                    *val,
                    val.sum(),
                    outer + val.sum(),
                    *costs,
                ]


def write(root, name, columns, rows, rules):
    with (root / name).open("x") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(columns.split())
        for cfg in rules:
            out.writerows(rows(*cfg))
            stream.flush()


if __name__ == "__main__":
    root = Path(sys.argv[1])
    write(
        root,
        "ball.csv",
        "grid ell freq xmax b R U rho slope G fd3 fd4 fd5 fd6",
        concentric,
        [(6, 10, 64, 40), (10, 16, 96, 55), (16, 24, 144, 72)],
    )
    write(
        root,
        "layers.csv",
        "grid ell freq cutoff a R fraction c r1 r2 d outer TE TM delta offset fd3 fd4 fd5",
        cases,
        [(3, 12, 64, 40), (5, 20, 96, 56), (7, 28, 128, 64)],
    )
