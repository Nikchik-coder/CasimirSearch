"""Disjoint faces of a unit channel, with gap-dependent mesh redistribution."""

from dataclasses import dataclass
from itertools import combinations

import numpy as np

from .mesh import Surface, triangulate


@dataclass(frozen=True)
class Case:
    family: str
    count: int
    params: tuple = ()
    side: float = 0.3
    floor: float = 0.1


def area(body):
    a, b, c = body.triangles.transpose(1, 0, 2)
    return float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() * 0.5)


def audit(case, bodies, extra=(), *, full=True):
    """Prove separation of full panels along a set of unit directions."""
    if len(bodies) != case.count or not 0 < case.side <= 1 or case.floor <= 0:
        raise ValueError("Invalid enclosure")
    axes = np.vstack([np.eye(3), *extra]).T
    axes /= np.linalg.norm(axes, axis=0)
    bounds = []
    for b in bodies:
        p = b.triangles.reshape(-1, 3) @ axes
        bounds.append((p.min(0), p.max(0)))

    def distance(a, b):
        return float(np.maximum(a[0] - b[1], b[0] - a[1]).max())

    half = case.side / 2 * np.abs(axes).sum(0)
    clearance = min(distance(b, (-half, half)) for b in bounds)
    gap = min((distance(a, b) for a, b in combinations(bounds, 2)), default=None)
    total = sum(map(area, bodies))
    if (
        clearance < 0.35 - 1e-10
        or (gap is not None and gap < case.floor - 1e-10)
        or (full and abs(total - 18) > 2e-7)
    ):
        raise ValueError((case, clearance, gap, total))
    return {
        "clearance": clearance,
        "gap": gap,
        "area": total,
        "faces": sum(len(b.triangles) for b in bodies),
    }


def axis(span, pitch, gap=None, features=()):
    n = max(2, round(span / pitch))
    t = np.linspace(-0.5, 0.5, n + 1)
    if gap is None:
        return span * t
    # Match density to proximity of the other conducting faces. Bound the
    # grading to keep thin panels away from badly conditioned aspect ratios.
    p = np.linspace(-span / 2, span / 2, 2049)
    distance = np.min([abs(p - f) for f in (*features, -span / 2, span / 2)], axis=0)
    scale = max(gap, pitch * 0.45)
    monitor = 1 + min(2.6, 1.25 * pitch / gap) * np.exp(-((distance / scale) ** 2))
    mass = np.r_[0, np.cumsum(monitor[1:] + monitor[:-1])]
    return np.interp(np.linspace(0, mass[-1], n + 1), mass, p)


def channel(case, cells, adaptive):
    gap, length = case.params
    if not 0.01 <= gap <= 0.30 or not 1 <= length <= 3 or case.count != 6:
        raise ValueError("Invalid six-body channel")
    h = 1 - 2 * gap
    w = np.sqrt(9 - h * length - h * h)

    def grid(span, features=()):
        return axis(span, 3 / cells, gap if adaptive else None, features)

    x, y, z = np.eye(3)
    for n, u, v, a, b in [
        (z, x, y, grid(w, (-0.5, 0.5)), grid(w, (-0.5, 0.5))),
        (x, y, z, grid(length, (-0.5, 0.5)), grid(h)),
        (y, x, z, grid(h), grid(h)),
    ]:
        r, s = np.meshgrid(a, b, indexing="ij")
        for d in (-0.5, 0.5):
            yield triangulate(d * n + r[..., None] * u + s[..., None] * v)


def reverse_diagonals(bodies):
    return [
        Surface(b.triangles.reshape(-1, 6, 3)[:, [0, 1, 5, 1, 2, 5]].reshape(-1, 3, 3))
        for b in bodies
    ]
