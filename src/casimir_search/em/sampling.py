"""Interpolate the same linear current basis to independent quadrature nodes."""

import numpy as np
from scipy.sparse import csr_matrix, eye, kron

from .basis import Currents
from .refinement import subdivide


def transfer(currents, triangles, points, weights):
    """Interpolate, replacing the original area/3 weights by area * w."""
    change = 3 * weights[:, None] * (2 * points - 1 / 3)
    matrix = kron(eye(len(triangles), format="csr"), csr_matrix(change), format="csr")
    xyz = (points @ triangles).reshape(-1, 3)
    blocks = tuple(
        (slice(a.start // 3 * len(points), a.stop // 3 * len(points)), b)
        for a, b in currents.blocks
    )
    return Currents(
        xyz,
        tuple(matrix @ c for c in currents.components),
        matrix @ currents.divergence,
        blocks,
    )


def probe_sampling(currents, triangles, degree):
    """Symmetric degree-five or degree-eight triangular cubature."""
    if degree == 2:
        return currents
    if degree == 5:
        center = 0.225
        orbits = [
            (0.470142064105115, 0.132394152788506),
            (0.101286507323456, 0.125939180544827),
        ]
    elif degree == 8:
        center = 0.144315607677787
        orbits = [
            (0.459292588292723, 0.095091634267285),
            (0.170569307751760, 0.103217370534718),
            (0.050547228317031, 0.032458497623198),
        ]
    else:
        raise ValueError("Choose probe degree 2, 5 or 8")
    points = [[1 / 3] * 3]
    weights = [center]
    for a, w in orbits:
        points.extend(np.roll([1 - 2 * a, a, a], i) for i in range(3))
        weights.extend([w] * 3)
    if degree == 8:
        scalene = [0.008394777409958, 0.263112829634638, 0.728492392955404]
        for x in (scalene, scalene[::-1]):
            points.extend(np.roll(x, i) for i in range(3))
            weights.extend([0.027230314174435] * 3)
    return transfer(currents, triangles, np.asarray(points), np.asarray(weights))


def composite_sampling(currents, triangles, level):
    """Independent composite integration grid. Keep the original edge unknowns."""
    if not 1 <= level <= 3 or len(triangles) * 4**level > 4096:
        raise ValueError(
            "Composite integration requires 1–3 levels and at most 4096 subpanels"
        )
    sub = np.eye(3)[None]
    for _ in range(level):
        sub = subdivide(sub)
    points = ((np.eye(3) / 2 + 1 / 6) @ sub).reshape(-1, 3)
    refined = (sub[None] @ triangles[:, None]).reshape(-1, 3, 3)
    return transfer(
        currents, triangles, points, np.full(len(points), 1 / len(points))
    ), refined
