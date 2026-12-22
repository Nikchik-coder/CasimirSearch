"""Outward radial level sets over clearance-matched support surfaces."""

from functools import lru_cache
from itertools import product

import numpy as np
from scipy.interpolate import BSpline

from .rounded_family import radial_points


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


SITES = np.array([v for v in product(range(-2, 3), repeat=3) if max(map(abs, v)) == 2])
ORBIT = ["".join(map(str, sorted(abs(v)))) for v in SITES]


@lru_cache(None)
def power_radius(p, side):
    """Circumscribe box + ball in an equal-axis p ball, p>2.

    At a stationary point all positive direction cosines u solve
    (t+h*u)^(p-1)/u = constant, with at most two roots. A repeated
    larger root has positive constrained second variation. Thus two
    of the smaller coordinates are equal (or all three are equal).
    A zero coordinate cannot maximize when t>0. Sample the resulting
    circular arc and bound interpolation error by M*step²/8.
    """
    if not 2 < p <= 64 or side <= 0:
        raise ValueError("Invalid power")
    a, step = np.linspace(0, np.arccos(1 / np.sqrt(3)), 4097, retstep=True)
    t, h = side / 2, 0.35
    x = t + h * np.cos(a)
    y = t + h * np.sin(a) / np.sqrt(2)
    # ||Hessian of p norm||_2 <= (p-1) / ||point||_p.
    return (
        np.max((x**p + 2 * y**p) ** (1 / p))
        + (h + (p - 1) * h * h / x.min()) * step**2 / 8
    )


def lift(u, modes):
    """Signed controls are squared for a smooth nonnegative displacement."""
    tag, *values = modes
    if tag in ("bump", "pit"):
        amp, i, *radius = values
        width = radius[0] if radius else 0.14
        if not 0 < width < 1:
            raise ValueError("Invalid cap")
        z = np.maximum(0.0, 1.0 - (1 - u @ unit(SITES[int(i)])) / width) ** 3
        return amp * (z if tag == "bump" else 1 - z)
    if tag == "zones":
        # Cubic invariants, independent weights at face, edge and corner.
        a, b, c = np.sort(u * u, axis=1).T
        return np.column_stack([(c - b) ** 2, 4 * (b - a) ** 2, 9 * a * a]) @ values
    if tag == "wave":
        amp, freq = values
        return amp * np.prod(np.cos(freq * u), axis=1) ** 2
    if tag == "spline":
        knots = [-1] * 4 + [0] + [1] * 4
        basis = BSpline(knots, np.eye(5), 3)(u.clip(-1, 1))
        z = np.einsum(
            "ni,nj,nk,ijk->n",
            *basis.transpose(1, 0, 2),
            np.reshape(values, (5,) * 3),
            optimize=True,
        )
        return 0.12 * z * z
    if tag == "level":
        # Zero of ||x|| - R_offset(u) - amplitude * f(u)^2.
        a, b, c = u.T
        f = np.column_stack(
            [
                np.ones(len(u)),
                a,
                b,
                c,
                a * b,
                b * c,
                c * a,
                a * a - b * b,
                3 * c * c - 1,
                np.sin(6 * a) * np.cos(5 * b),
                np.sin(5 * b) * np.cos(6 * c),
                np.sin(6 * c) * np.cos(5 * a),
            ]
        )
        return 0.008 * (f @ values) ** 2
    raise ValueError(tag)


def surface(directions, s):
    u = unit(directions)
    if s.modes and s.modes[0] == "power":
        p = s.modes[1]
        return u * (power_radius(p, s.side) / np.linalg.norm(u, ord=p, axis=1))[:, None]
    if s.target != "cube":
        from .targets import offset

        base = offset(u, s)[0]
    else:
        base = radial_points(u, s.k, s.side)
    return expand(base, s)


def expand(points, s):
    if not s.modes:
        return points
    d = lift(unit(points), s.modes)
    if s.port:
        d *= np.clip(
            (np.linalg.norm(points[:, :2], axis=1) * 2 / s.port - 1.04) * 2, 0, 1
        )
    if s.gap:
        # Fixed seam witnesses on the 12 symmetry planes.
        a, b, c = np.sort(abs(points), axis=1).T
        d *= np.minimum(1.0, (a + abs(c - b - s.gap / np.sqrt(2))) / 0.08)
    if not np.all(np.isfinite(d) & (d >= 0)):
        raise ValueError("Require outward deformations")
    return points + unit(points) * d[:, None]


def deform(mesh, s):
    x, i = np.unique(np.concatenate(mesh).reshape(-1, 3), axis=0, return_inverse=True)
    moved = (
        surface(x, s) if s.target != "cube" or s.modes[0] == "power" else expand(x, s)
    )
    return np.split(
        moved[i.ravel()].reshape(-1, 3, 3), np.cumsum(list(map(len, mesh)))[:-1]
    )


def position_normal(d, s):
    p = surface(d, s)
    u = unit(d)
    e = unit(np.cross(u, np.eye(3)[np.argmin(abs(u), axis=1)]))

    def diff(tangent):
        return surface(u + 1e-5 * tangent, s) - surface(u - 1e-5 * tangent, s)

    normal = unit(np.cross(diff(e), diff(np.cross(u, e))))
    return p, normal


def surface_area(s, n=32):
    """Solid-angle integration, independent of the clearance-adjusted mesh."""
    x, w = np.polynomial.legendre.leggauss(n)
    v, z = np.meshgrid(x, x)
    d = np.column_stack([np.ones(v.size), v.ravel(), z.ravel()])
    weight = np.outer(w, w).ravel() / np.linalg.norm(d, axis=1) ** 3
    rays = np.concatenate(
        [np.roll(d * [sign, 1, 1], i, axis=1) for i in range(3) for sign in (-1, 1)]
    )
    p, normal = position_normal(rays, s)
    return float(
        np.tile(weight, 6) @ (np.sum(p * p, axis=1) / np.sum(unit(p) * normal, axis=1))
    )
