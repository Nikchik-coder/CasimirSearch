"""Target volume and full-axis integration rules. Lengths use the clear radius."""

from functools import lru_cache

import numpy as np


@lru_cache(None)
def rule(n, lo, hi):
    x, w = np.polynomial.legendre.leggauss(n)
    return (hi + lo) / 2 + (hi - lo) * x / 2, (hi - lo) * w / 2


def cylinder(nr=1, na=6, nz=3, radius=0.35, half=0.4):
    # Uniform measure in squared radius and z.
    r, wr = rule(nr, 0.0, 1.0)
    z, wz = rule(nz, -1.0, 1.0)
    phi = 2 * np.pi * np.arange(na) / na
    p = np.array(
        [
            (radius * np.sqrt(t) * np.cos(a), radius * np.sqrt(t) * np.sin(a), half * b)
            for t in r
            for a in phi
            for b in z
        ]
    )
    weights = (
        wr[:, None, None] * np.ones((1, na, 1)) * wz[None, None, :] / (2 * na)
    ).ravel()
    return p, weights


def axis(z):
    return np.column_stack([np.zeros((len(z), 2)), z])


def whole_ray(n=32):
    # finite core plus two semi-infinite tails, z=+/-4/t
    z, w = rule(n, -4.0, 4.0)
    t, v = rule(max(10, n // 2), 0.0, 1.0)
    return axis(np.r_[z, 4 / t, -4 / t]), np.r_[w, 4 * v / t**2, 4 * v / t**2]


def ball(nr=3, na=12, nz=7, radius=0.25):
    """Average over a centered ball using the radial volume measure r² dr."""
    from scipy.special import roots_jacobi

    if not np.isfinite(radius) or radius <= 0 or min(nr, na, nz) < 1:
        raise ValueError("A ball requires positive radius and quadrature orders")
    x, wr = roots_jacobi(nr, 0, 2)
    z, wz = rule(nz, -1.0, 1.0)
    phi = 2 * np.pi * np.arange(na) / na
    directions = np.array(
        [
            (np.sqrt(1 - t * t) * np.cos(a), np.sqrt(1 - t * t) * np.sin(a), t)
            for a in phi
            for t in z
        ]
    )
    points = (radius * (x + 1)[:, None, None] / 2 * directions).reshape(-1, 3)
    weights = (3 * wr[:, None] * np.tile(wz, na) / (16 * na)).ravel()
    return points, weights
