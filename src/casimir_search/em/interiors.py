"""Spherical and cubic Maxwell controls on symmetry-reduced volume rules."""

import numpy as np
from scipy.special import roots_legendre

from .radial_stress import response


def unit_rule(n):
    x, w = roots_legendre(n)
    return (x + 1) * 0.5, w * 0.5


def cube_octant(side, grid):
    x, w = unit_rule(grid)
    return (
        np.stack(np.meshgrid(x, x, x, indexing="ij"), axis=-1).reshape(-1, 3)
        * side
        / 2,
        np.prod(np.meshgrid(w, w, w, indexing="ij"), axis=0).ravel() * side**3,
    )


def cube_tensor(x, side, order=112, *, separable=False):
    """Full static tensor on a tensor grid of physical coordinates (same axis rule)."""
    x = np.asarray(x, float) / side
    gap = 0.5 - np.max(abs(x))
    if gap <= 0 or side <= 0 or order < 1:
        raise ValueError("Interior grid required")
    # Poisson zero term below t=.04, direct images above. Cubic translations
    # are isotropic. Odd numbers of plane reflections cancel by EM duality.
    t0 = 0.04
    y, w = unit_rule(order)
    span = np.log(48 / (2 * gap) ** 2 / t0)
    t = t0 * np.exp(y * span)
    w = w * t * t * span
    n = np.arange(-19, 20, dtype=float)
    a = np.exp(-t[:, None] * (2 * n) ** 2)
    s = a.sum(1)
    ell = ((2 * t[:, None] * (2 * n) ** 2 - 1) * a).sum(1)
    d = 2 * n[:, None] + 1 + 2 * x
    v = np.exp(-t[:, None, None] * d**2)
    r = v.sum(1)
    first = (v * d).sum(1)
    second = (v * (2 * t[:, None, None] * d**2 - 1)).sum(1)
    base = t0**2 / 2 - np.pi**1.5 * np.sqrt(t0) / 4 + w @ (1 - s**3)
    if separable:
        return ((w * ell)[:, None] * r).T @ r / (np.pi**2 * side**4) + base / (
            3 * np.pi**2 * side**4
        )
    T = np.zeros((len(x),) * 3 + (4, 4))
    T += np.diag([base, base / 3, base / 3, base / 3])

    def pair(coef, f, g):
        return (coef[:, None] * f).T @ g

    for i in range(3):
        j, k = sorted({0, 1, 2} - {i})

        def lift(z, i=i):
            return np.expand_dims(z, i)

        density = lift(pair(w * ell, r, r))
        T[..., 0, 0] += density
        parallel = lift(pair(w * s, r, r)) + np.pi**1.5 * np.sqrt(t0) / 4
        # The transverse difference cancels the isotropic part. Reconstruct
        # their sum by tracelessness after heat-time integration.
        split = lift(pair(w * s, second, r) - pair(w * s, r, second))
        T[..., i + 1, i + 1] += parallel
        T[..., j + 1, j + 1] += (density - parallel + split) / 2
        T[..., k + 1, k + 1] += (density - parallel - split) / 2
        T[..., j + 1, k + 1] = T[..., k + 1, j + 1] = lift(
            pair(2 * t * w * s, first, first)
        )
    return T.reshape(-1, 4, 4) / (np.pi**2 * side**4)


def spherical(radius, r, quality=1, inner=0):
    """Local principal stresses, both Green orders and radius derivative."""
    r = np.asarray(r, float)
    gap = min(radius - r.max(), r.min() - inner if inner else np.inf)
    if gap <= 0 or inner < 0 or r.min() <= 0:
        raise ValueError("Radii must be ordered")
    cut = (14 + 6 * quality) / gap
    modes = int(np.ceil(cut * radius)) + 5
    order = int((64 + 28 * quality) * max(1, (radius / gap / 8) ** 0.32))
    # Bound memory used by downward recurrence for large aspect ratios.
    batch = max(1, int(5e6 / (modes * order)))
    values = []
    for group in np.array_split(r, int(np.ceil(len(r) / batch))):
        # The outer term is independent of the auxiliary inner radius.
        z = response(inner or 0.1 * group.min(), radius, group, modes, order, cut)
        if inner:
            np.testing.assert_allclose(
                z[:3].sum(0), z[3:5].sum(0), rtol=1e-8, atol=5e-8
            )
        values.append(z)
    return np.concatenate(values, axis=-1)
