"""Small topology probes with explicit manifold and separation tests."""

import numpy as np

from .shell import grid_faces


def handle(panel, n):
    """Raise a rectangular loop on two cells of the +z chart, leaving the rest untouched."""
    m = n // 2
    faces = panel.reshape(n, n, 2, 3, 3)
    keep = np.ones((n, n), dtype=bool)
    keep[[m - 2, m + 1], m] = False
    out = list(faces[keep].reshape(-1, 3, 3))
    # Occupied hexahedra, omit bottom of the two feet.
    cells = {(0, 0), (3, 0)} | {(i, 1) for i in range(4)}
    for i, k in sorted(cells):
        x, y, z = faces[m - 2 + i, m].reshape(-1, 3).T
        if not np.allclose(z, 0.50):
            raise ValueError("Handle requires a flat landing")
        lo = np.array([min(x), min(y), (0.50, 0.57)[k]])
        hi = np.array([max(x), max(y), (0.57, 0.64)[k]])
        for axis in range(3):
            for side in (-1, 1):
                if (axis == 0 and (i + side, k) in cells) or (
                    axis == 2 and (k + side < 0 or (i, k + side) in cells)
                ):
                    continue
                a = lo.copy()
                if side > 0:
                    a[axis] = hi[axis]
                b, c = [np.eye(3)[(axis + j) % 3] * (hi - lo) for j in (1, 2)]
                for v in ([a, a + b, a + b + c], [a, a + b + c, a + c]):
                    out.append(v[::side])
    return np.array(out)


def overlap():
    """Stagger two external plates over opposing holes with a 0.06 axial gap."""
    x, y = np.meshgrid(*[np.linspace(-0.10, 0.10, 5)] * 2, indexing="ij")
    return [
        grid_faces(
            np.stack([x + 0.03 * sign, y, np.full_like(x, sign * 0.56)], axis=-1)
        )
        for sign in (-1, 1)
    ]
