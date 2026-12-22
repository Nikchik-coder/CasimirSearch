"""Numerical reading of A.A. Saharian, arXiv:0708.1187, Eqs. 14.15, 14.17 and 14.20.
This is a CLOSED, connected, perfectly conducting shell in the Maxwell vacuum.
Densities are in hbar*c/L**4. All lengths are in L. Requires NumPy and SciPy.
"""

from functools import lru_cache
from itertools import combinations_with_replacement
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import ive, kve, roots_legendre


@lru_cache(None)
def rule(n, lo, hi):
    x, w = roots_legendre(n)
    return (hi + lo) / 2 + (hi - lo) * x / 2, w * ((hi - lo) / 2)


def density_coeff(t, lmax=18, nk=100, cut=56.0):
    """Return a**4*rho/(hbar*c) at r/a=t in [0,1). Use away from the boundary."""
    if not 0 <= t < 1:
        raise ValueError("outside the shell")
    x, w = rule(nk, 0.0, cut)
    vals = []
    for l in range(1, lmax + 1):
        nu = l + 0.5
        I = ive(nu, x)
        K = kve(nu, x)
        # 0.5+x I'/I and 0.5+x K'/K. The omitted factor in the ratio is exp(-2x).
        den = l + 1 + x * ive(nu + 1, x) / I
        num = l + 1 - x * kve(nu + 1, x) / K
        B = (K / I) * (1 + num / den)
        if t == 0:
            # limit of F_epsilon as y tends to zero
            F = np.full_like(x, 4 / (3 * pi) if l == 1 else 0.0)
        else:
            y = x * t
            J = ive(nu, y)
            D = ive(nu + 1, y) + (l + 1) * J / y
            F = (D**2 + (l * (l + 1) / y**2 - 1) * J**2) / y
        vals.append(
            -(2 * l + 1)
            / (8 * pi**2)
            * np.dot(w, x**3 * B * F * np.exp(-2 * x * (1 - t)))
        )
    return sum(vals)


def center_independent():
    # Cross-check with Eq. 8.32 of hep-th/0002239 in an exponentially decaying representation.
    def f(x):
        if x < 0.0005:
            return 0.75 - 1.125 * x * x + x**3 - 927 * x**4 / 2800
        e = np.exp(-2 * x)
        return (
            x**3
            * e
            * (
                1 / ((x - 1) / (x + 1) + e)
                - 1 / ((x * x - x + 1) / (x * x + x + 1) - e)
            )
        )

    return -quad(f, 0.0, 45.0, epsabs=5.0e-11)[0] / (2 * pi * pi)


def cube_average(a, side, nc, lmax, nk, cut):
    if side * sqrt(3) / 2 >= a:
        raise ValueError("the cube intersects the shell")
    x, w = rule(nc, 0.0, 1.0)
    # Octant symmetry and permutation symmetry of the centered cube
    result = 0.0
    for i, j, k in combinations_with_replacement(range(nc), 3):
        t = side * sqrt(x[i] ** 2 + x[j] ** 2 + x[k] ** 2) / (2 * a)
        count = 1 if i == k else (3 if i == j or j == k else 6)
        result += count * w[i] * w[j] * w[k] * density_coeff(t, lmax, nk, cut)
    return result / a**4


if __name__ == "__main__":
    c = density_coeff(0.0)
    print(
        "Center coefficient via partial waves and independent center expression:",
        c,
        center_independent(),
    )
    assert abs(c - center_independent()) < 2e-7
    side = 0.30
    print("case,radius,clearance,area,cube_order,ell_max,x_order,cutoff,center,mean")
    for label, a in [
        ("clearance", 0.35 + side * sqrt(3) / 2),
        ("area", sqrt(18 / (4 * pi))),
    ]:
        means = []
        for settings in [(4, 10, 64, 40.0), (6, 15, 88, 48.0), (8, 20, 120, 60.0)]:
            mean = cube_average(a, side, *settings)
            print(
                label,
                a,
                a - side * sqrt(3) / 2,
                4 * pi * a * a,
                *settings,
                c / a**4,
                mean,
                sep=",",
                flush=True,
            )
            means.append(mean)
        assert abs(means[-1] - means[-2]) < 2e-6
