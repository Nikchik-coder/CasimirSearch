"""Variable six-face enclosure with a certified empty box and separated rims."""

import numpy as np

from .enclosure import area, axis
from .mesh import Surface, triangulate

# One row per face, in z-, z+, x-, x+, y-, y+ order. Positive normal
# shifts, two slopes, signed bow, edge scallop, two spans, area split.
DIM = 48


def seed(length=2.6):
    p = np.zeros((6, 8))
    p[2:4, 5] = np.clip((length - 2.0) / 0.95, -1.0, 1.0)
    return p.ravel()


def surfaces(case, cells, adaptive):
    p = np.asarray(case.params, float).reshape(6, 8)
    if (
        case.count != 6
        or case.floor != 0.1
        or not np.isfinite(p).all()
        or abs(p).max() > 1
        or not 0.3 <= case.side <= 0.9
    ):
        raise ValueError("Invalid wall parameters")
    r = 0.35 + case.side / 2
    h = 2 * (r - case.floor)
    x, y, z = np.eye(3)
    pitch = 3 / cells
    built = []
    share = 0.5 + 0.09 * (p[0, 7] - p[1, 7])
    for i in [2, 3, 4, 5, 0, 1]:
        shift, du, dv, bow, rim, f, g, split = p[i]
        if i == 0:
            budget = 18 - sum(area(shape) for _, shape in built)
            if budget <= 0:
                raise ValueError("Insufficient roof material")
        if i < 2:
            span = np.sqrt(budget * (share if i == 0 else 1 - share))
            aspect = np.exp(0.22 * (f - g))
            a, b = span * aspect, span / aspect
            n, u, v = z, x, y
        elif i < 4:
            a, b = 2 + 0.95 * f, h * (1 - 0.28 * abs(g))
            n, u, v = x, y, z
        else:
            a, b = h * (1 - 0.32 * abs(f)), h * (1 - 0.32 * abs(g))
            n, u, v = y, x, z

        def nodes(length):
            return (
                2
                * axis(length, pitch, case.floor if adaptive else None, (-r, r))
                / length
            )

        s, t = np.meshgrid(nodes(a), nodes(b), indexing="ij")
        patch = (1 - s * s) * (1 - t * t)
        rise = 0.04 * (abs(du) + du * s + abs(dv) + dv * t) + 0.12 * abs(bow) * (
            patch if bow >= 0 else 1 - patch
        )
        # A scallop retracts one pair of opposite edges inside its support.
        sx = s * (1 - 0.24 * max(0, rim) * (1 - t * t))
        ty = t * (1 + 0.24 * min(0, rim) * (1 - s * s))
        direction = (-1) ** (i + 1) * n
        origin = (r + 0.16 * abs(shift)) * direction
        if 2 <= i < 4:
            origin = origin + 0.18 * split * u
        if i >= 4:
            origin = origin + 0.14 * h * abs(f) * split * u
        shape = triangulate(
            a / 2 * sx[..., None] * u
            + b / 2 * ty[..., None] * v
            + rise[..., None] * direction
        )
        built.append((origin, shape))
    # Pay for all lateral area first. Scale the two roof patches independently
    # to split the remaining area. Scaling about each support plane preserves
    # both the inner envelope and the gap certificate.
    for i, (origin, shape) in enumerate(built[4:] + built[:4]):
        scale = 1.0
        if i < 2:
            scale = np.sqrt(budget * (share if i == 0 else 1 - share) / area(shape))
        yield Surface(origin + scale * shape.triangles)
