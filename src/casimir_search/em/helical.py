"""Non-axisymmetric open PEC sheets. Length unit is one axial clearance."""

import numpy as np

from .mesh import Surface


def helical(scale, turns, n, layers, amplitude=0.36):
    t, phi = np.meshgrid(
        np.linspace(0, 1, layers + 1), np.arange(n) * 2 * np.pi / n, indexing="ij"
    )
    wave = 0 if turns is None else np.cos(phi - 2 * np.pi * turns * t)
    r = (1 + (0.83 + amplitude * wave) * np.sin(np.pi * t) ** 2) / np.cos(np.pi / n)
    if abs(amplitude) > 0.83 or n < 4 or layers < 2 or scale <= 0:
        raise ValueError("Infeasible open tube")
    # Each facet lies in one wedge. Projection on its bisector is at least one.
    a = np.stack([r * np.cos(phi), r * np.sin(phi), scale * (t - 0.5)], -1)
    b = np.roll(a, -1, axis=1)
    c = np.stack([a[:-1], b[:-1], b[1:], a[1:]], 2)
    if turns is not None and turns < 0:
        c = c[:, :, [1, 2, 3, 0]]
    return Surface(c[:, :, [0, 1, 2, 0, 2, 3]].reshape(-1, 3, 3))
