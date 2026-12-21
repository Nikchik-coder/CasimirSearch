"""Deterministic mesh families and one-variable-at-a-time convergence designs."""

from dataclasses import dataclass, replace
from math import isqrt

import numpy as np
from scipy.spatial import ConvexHull

from .mesh import Surface, spline_points, square


@dataclass(frozen=True)
class Case:
    shape: str
    faces: int = 1000
    order: int = 32
    grid: int = 10
    cutoff: float = 32.0
    width: float = 3.0
    grading: float = 0.0

    @property
    def extent(self):
        return 0.6 if self.shape == "shell" else 0.3


def sequences(shape):
    base = Case(shape)
    return {
        "mesh": [replace(base, faces=n) for n in (250, 500, 1000, 2000, 4000)],
        "order": [replace(base, order=n) for n in (16, 32, 64, 128)],
        "grid": [replace(base, grid=n) for n in (10, 20, 40)],
        "cutoff": [replace(base, cutoff=n, order=64) for n in (24.0, 32.0, 48.0)],
    }


def sphere(faces):
    """Convex hull of F/2+2 Fibonacci points on a unit sphere."""
    if faces < 4 or faces % 2:
        raise ValueError("A closed sphere requires an even triangle count")
    n = faces // 2 + 2
    i = np.arange(n)
    z = 1 - (2 * i + 1) / n
    rho = np.sqrt(1 - z * z)
    phi = np.pi * (3 - np.sqrt(5)) * i
    v = np.column_stack([rho * np.cos(phi), rho * np.sin(phi), z])
    return Surface(v[ConvexHull(v).simplices])


def patch_parameters(faces, grading=0.0):
    """Use a regular interior, adding faces only around the outermost ring."""
    n = isqrt(faces // 2)
    if n < 3 or not 0 <= grading <= 3:
        raise ValueError("Invalid patch resolution or grading")
    extra = faces - 2 * n * n
    # Visit outer cells in cyclic order. Replacing two triangles with a fan
    # of four adds two faces. A single rim split handles an odd face count.
    ring = (
        [(i, 0) for i in range(n - 1)]
        + [(n - 1, i) for i in range(n - 1)]
        + [(i, n - 1) for i in range(n - 1, 0, -1)]
        + [(0, i) for i in range(n - 1, 0, -1)]
    )
    count = extra // 2
    centers = {ring[(i * len(ring)) // count] for i in range(count)}
    triangles = []
    for i in range(n):
        for j in range(n):
            a, b, c, d = (i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)
            if (i, j) in centers:
                v = (i + 0.5, j + 0.5)
                triangles.extend([[b, c, v], [c, d, v], [d, a, v]])
            else:
                v = c
                triangles.append([a, c, d])
            if extra % 2 and (i, j) == (0, 0):
                triangles.extend([[a, (0.5, 0), v], [(0.5, 0), b, v]])
            else:
                triangles.append([a, b, v])
    uv = np.asarray(triangles, float) / n
    if grading:
        uv = (1 + np.sinh(grading * (2 * uv - 1)) / np.sinh(grading)) / 2
    return uv


def scene(case, controls):
    if case.shape == "shell":
        return [sphere(case.faces)]
    if case.shape in ("one_plane", "two_planes"):
        count = 1 if case.shape == "one_plane" else 2
        n = isqrt(case.faces // (2 * count))
        if n * n * 2 * count != case.faces:
            raise ValueError("Width controls require complete regular grids")
        return [square(case.width, z, n) for z in (-0.5, 0.5)[:count]]
    if case.faces % 2:
        raise ValueError("Paired surfaces require even total face count")
    uv = patch_parameters(case.faces // 2, case.grading)
    if case.shape == "flat":
        xy = (uv - 0.5) * case.width
        return [Surface(np.dstack((xy, np.full(xy.shape[:2], z)))) for z in (-0.5, 0.5)]
    if case.shape == "bowls":
        return [Surface(spline_points(c, uv)) for c in controls]
    raise ValueError(f"Unknown scene {case.shape}")


def width_series():
    # Keep the spacing and central diagonal orientation fixed as rims move.
    return [
        Case(
            shape,
            faces=2 * count * (width * resolution) ** 2,
            width=float(width),
            grid=1,
        )
        for resolution in (4, 8)
        for width in (2, 3, 4)
        for shape, count in (("one_plane", 1), ("two_planes", 2))
    ]


def subdivide(triangles):
    """Split each triangle at its edge midpoints without altering its support."""
    a, b, c = np.asarray(triangles).transpose(1, 0, 2)
    d, e, f = (a + b) / 2, (b + c) / 2, (c + a) / 2
    return np.stack([a, d, f, d, b, e, f, e, c, d, e, f], axis=1).reshape(
        -1, 3, a.shape[1]
    )


def controlled_pair(controls, cells, grading):
    """Separate support changes from refining the basis on a fixed polyhedron."""
    uv = patch_parameters(2 * cells * cells, grading)
    base = [Surface(spline_points(c, uv)) for c in controls]
    yield "base", base
    yield "split", [Surface(subdivide(b.triangles)) for b in base]
    yield "resampled", [Surface(spline_points(c, subdivide(uv))) for c in controls]
