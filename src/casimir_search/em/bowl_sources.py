"""Second, mesh-free boundary chart for the open spherical layer."""

import numpy as np

from .convexity import H, V, layer_grid
from .hadamard import Boundary, Sources
from .radial import unit


def open_layer(angle, dx, depth, delta, grid, *, h=H):
    """Meridian panels for collocation. Ring counts stay fixed within each pair."""
    if not (
        0.05 <= h <= 0.35
        and 35 <= angle <= 75
        and 0.06 <= dx <= 0.2
        and 0.06 <= depth <= 0.2
        and 0 <= delta <= 0.06
    ):
        raise ValueError("Outside regular open-shell chart")
    c = 0.70
    alpha = np.deg2rad(angle)
    d = np.cbrt(c**3 + 3 * V / (2 * np.pi * (1 + np.cos(alpha))))
    a, R = c - h, d + h
    if depth >= c * np.sin(alpha) - h:
        raise ValueError("Exterior sources would cross the axis")
    # Parameter along the undeformed meridian. The short straight segment
    # at the cut is included in the chart even if it gets no midpoint.
    outer = R * (np.pi - alpha)
    mid = outer + h * np.pi / 2
    end = mid + (d - c)
    lip = end + h * np.pi / 2
    length = lip + a * (np.pi - alpha)
    count = int(np.ceil(length / dx))
    ds = length / count
    rows = []

    def radial(t):
        return np.array([np.sin(t), np.cos(t)])

    for i in range(count):
        s = (i + 0.5) * ds
        speed = 1.0
        if s <= outer:
            normal = radial(np.pi - s / R)
            x = R * normal
        elif s <= lip:
            radius = d - np.clip(s - mid, 0, d - c)
            t = (s - outer - (d - radius)) / h
            normal = radial(alpha - t)
            x = radius * radial(alpha) + h * normal
        else:
            t = alpha + (s - lip) / a
            x = a * radial(t)
            normal = -radial(t)
        rho = x[0]
        if s > lip and t > np.pi / 2:
            r = a - delta * np.cos(t) ** 2
            dr = 2 * delta * np.cos(t) * np.sin(t)
            x = r * radial(t)
            normal = unit(-x + dr * radial(t + np.pi / 2))
            speed = np.hypot(r, dr) / a
        size = max(4, 4 * round(2 * np.pi * rho / (4 * dx)))
        phi = (np.arange(size) + 0.5 * (i % 2)) * 2 * np.pi / size

        def xyz(v, phi=phi):
            return np.column_stack(
                [v[0] * np.cos(phi), v[0] * np.sin(phi), np.full(len(phi), v[1])]
            )

        rows.append(
            np.column_stack(
                [
                    xyz(x),
                    xyz(normal),
                    np.full(size, 2 * np.pi * x[0] * ds * speed / size),
                ]
            )
        )
    rows = np.vstack(rows)
    b = Boundary(rows[:, :3], rows[:, 3:6], rows[:, 6])
    if len(rows) > 3960 or b.area.sum() >= 18:
        raise ValueError("Source grid or area budget")
    p, w = layer_grid(c, d, alpha, grid)
    # Quarter turn symmetry of every ring for the scalar mean.
    if grid % 2:
        raise ValueError("Use an even grid")
    p = p.reshape(grid, 2 * grid, 2, 3)[:, : grid // 2].reshape(-1, 3)
    w = 4 * w.reshape(grid, 2 * grid, 2)[:, : grid // 2].ravel()
    return Sources(b, b.xyz + depth * b.normal), p, w
