"""Surface collocation and interior sources for the Dirichlet solver."""

from functools import lru_cache

import numpy as np

PI = np.pi


@lru_cache(None)
def directions(n, rot):
    j = np.arange(n) + 0.5
    h = 1 - 2 * j / n
    a = j * PI * (3 - np.sqrt(5.0))
    r = np.sqrt(1 - h * h)
    unit = np.column_stack([r * np.cos(a), r * np.sin(a), h])
    if rot:
        from scipy.spatial.transform import Rotation

        unit = (
            unit
            @ Rotation.from_rotvec([0.49 * rot, 0.73 * rot, 0.38 * rot]).as_matrix()
        )
    return unit


def nodes(bodies, points, n, eta=0.60, rot=0):
    if not 0 < eta < 1:
        raise ValueError("Interior source fraction must be in (0,1)")
    centers, axes = bodies
    for c, A in zip(centers, axes):
        if (np.linalg.norm((points - c) @ np.linalg.inv(A), axis=1) <= 1.0).any():
            raise ValueError("A probe touches a body")
    dr = directions(n, rot) @ axes
    return tuple((centers[:, None] + scale * dr).reshape(-1, 3) for scale in (1.0, eta))
