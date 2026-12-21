"""Six-body design coordinates, shape constraints and placements."""

import numpy as np
from scipy.spatial.distance import cdist

PI = np.pi
R0 = 0.34
ORDER = ("z", "angle_offset", "radial_log", "aspect_log", "tilt")
LOW = np.array([-2.2, -0.06, -0.25, 0.0, -PI / 2])
HIGH = np.array([2.2, 0.06, 0.25, 0.18, PI / 2])
ALT = (-1.0) ** np.arange(6)


def regular(h=1.0, u=0.0, v=0.0, tilt=0.0, signs=ALT):
    return np.column_stack(
        [
            h * np.asarray(signs),
            np.zeros(6),
            np.full(6, u),
            np.full(6, v),
            np.full(6, tilt),
        ]
    )


def aligned(h=1.0, u=0.0, v=0.0, tilt=0.0):
    d = regular(h, u, v, tilt)
    d[::2, 1] = PI / 3
    return d


def geometry(design):
    d = np.asarray(design, float)
    # Accept both the initial angular windows and an extended paired family.
    bound = HIGH.copy()
    bound[1] += PI / 3
    if (
        d.shape != (6, 5)
        or not np.isfinite(d).all()
        or np.any(d < LOW - 1e-10)
        or np.any(d > bound + 1e-10)
    ):
        raise ValueError("Design must have six rows within bounds")
    z, offset, u, v, tilt = d.T
    phi = np.arange(6) * PI / 3 + offset
    er = np.column_stack([np.cos(phi), np.sin(phi), np.zeros(6)])
    et = np.column_stack([-np.sin(phi), np.cos(phi), np.zeros(6)])
    ez = np.array([0.0, 0.0, 1.0])
    c, s = np.cos(tilt)[:, None], np.sin(tilt)[:, None]
    basis = np.stack([er, c * et + s * ez, -s * et + c * ez], axis=1)
    semi = R0 * np.exp(np.stack([u, -u / 2 + v, -u / 2 - v], axis=1))
    centers = (1 + semi[:, 0, None]) * er + z[:, None] * ez
    r = semi.max(axis=1)
    distances = cdist(centers, centers)
    np.fill_diagonal(distances, np.inf)
    if np.any(distances <= r[:, None] + r[None, :]):
        raise ValueError("Bounding balls intersect")
    return centers, semi[:, :, None] * basis


def rotate_upper(d, degrees):
    c, A = geometry(d)
    top = c[:, 2] > 0
    if np.min(np.abs(c[:, 2])) <= 0.6:
        raise ValueError("Triples are too close to the midplane for the twist sweep")
    a = np.deg2rad(60 - degrees)
    R = np.array(
        [[np.cos(a), np.sin(a), 0.0], [-np.sin(a), np.cos(a), 0.0], [0.0, 0.0, 1.0]]
    )
    c[top] = c[top] @ R
    A[top] = A[top] @ R
    return c, A
