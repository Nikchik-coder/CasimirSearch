"""Fixed equal-area spline controls for the flat versus curved validation pair."""

import numpy as np
from scipy.optimize import brentq

from casimir_search.quadrature import rule


def sheet_area(width, rise, order=24):
    """Smooth area of z=1/2+2h[(u-1/2)^2+(v-1/2)^2] at projected width w."""
    nodes, weights = rule(order, -0.5, 0.5)
    radius2 = nodes[:, None] ** 2 + nodes[None, :] ** 2
    return float(
        width * (weights @ np.sqrt(width**2 + 16 * rise**2 * radius2) @ weights)
    )


def matched_controls(rise):
    """Two mirrored cubic B-spline patches, each with area 9 and clearance 0.35."""
    if not np.isfinite(rise) or not 0 <= rise <= 0.3:
        raise ValueError("The benchmark fits within |z| <= 0.8")
    width = 3.0 if rise == 0 else brentq(lambda w: sheet_area(w, rise) - 9, 2.0, 3.0)
    # Coefficients of x and x^2 for the clamped cubic basis with a central knot.
    knots = np.array([0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]) - 0.5
    a, b, c = np.array([knots[i : i + 5] for i in (1, 2, 3)])
    x = (a + b + c) / 3
    x2 = (a * b + b * c + c * a) / 3
    u, v = np.meshgrid(x, x, indexing="ij")
    height = 0.5 + 2 * rise * (x2[:, None] + x2[None, :])
    return np.array(
        [np.stack([width * u, width * v, sign * height], axis=-1) for sign in (-1, 1)]
    )


def faceted_area(surface):
    a, b, c = surface.triangles.transpose(1, 0, 2)
    return float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2)
