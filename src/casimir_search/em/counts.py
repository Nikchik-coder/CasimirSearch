"""Fixed material comparisons at two common lower bounds on separation."""

from itertools import combinations, product

import numpy as np
from scipy.spatial import ConvexHull

from .enclosure import area, axis
from .mesh import Surface, triangulate

COUNTS = (2, 3, 4, 5, 6, 8, 12, 16, 20, 32)
REGULAR = {
    4: "tetrahedron",
    6: "cube",
    8: "octahedron",
    12: "dodecahedron",
    20: "icosahedron",
}


def _polygon(vertices, steps):
    # Triangular sectors share exactly the same radial edges.
    triangles = []
    for a, b in zip(vertices, np.roll(vertices, -1, axis=0), strict=True):
        points = {
            (i, j): (i * a + j * b) / steps
            for i in range(steps + 1)
            for j in range(steps + 1 - i)
        }
        for i in range(steps):
            for j in range(steps - i):
                u = points[i + 1, j]
                v = points[i, j + 1]
                triangles.append([points[i, j], u, v])
                if i + j < steps - 1:
                    triangles.append([u, points[i + 1, j + 1], v])
    return Surface(triangles)


def _normals(n):
    corners = np.array(list(product((-1.0, 1.0), repeat=3)))
    if n == 4:
        return corners[np.prod(corners, axis=1) > 0]
    if n == 6:
        return np.vstack([np.eye(3), -np.eye(3)])
    if n == 8:
        return corners
    phi = (1 + np.sqrt(5)) / 2
    ico = np.array(
        [
            np.roll([0.0, i, j * phi], k)
            for i in (-1, 1)
            for j in (-1, 1)
            for k in range(3)
        ]
    )
    if n == 12:
        return ico
    return ico[ConvexHull(ico).simplices].mean(1)


def polyhedron(case, cells):
    n = case.count
    if REGULAR[n] != case.family:
        raise ValueError("Wrong number of faces")
    normals = _normals(n)
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    # The polar of the convex hull of these face normals has inradius 1.
    eq = ConvexHull(normals).equations
    vertices = np.unique(np.round(-eq[:, :3] / eq[:, 3, None], 13), axis=0)
    axes = [a - b for a, b in combinations(normals, 2)]
    shift = case.floor / min(map(np.linalg.norm, axes))
    bodies = []
    for u in normals:
        p = vertices[np.isclose(vertices @ u, 1)] - u
        t = p[0]
        p = p[np.argsort(np.arctan2(p @ np.cross(u, t), p @ t))]
        steps = max(2, round(2 * cells / np.sqrt(n * len(p))))
        body = _polygon(p, steps)
        scale = np.sqrt(18 / (n * area(body)))
        bodies.append(Surface(body.triangles * scale + u * (scale + shift)))
    return bodies, [*normals, *axes]


def segments(case, cells):
    n = case.count
    width = np.sqrt(18 / n)
    # Choose angular patches whose full projected gap exceeds the common
    # floor even at the outermost latitudes. Normalize faceted area exactly.
    radius = max(1.65, n * (1.55 * width + 1.35 * case.floor) / (2 * np.pi))
    half = width / (2 * radius)
    t = np.linspace(-half, half, max(3, round(width * cells / 3)) + 1)
    lon, lat = np.meshgrid(t, t, indexing="ij")
    raw = triangulate(
        np.stack(
            [np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)], axis=-1
        )
    )
    r = np.sqrt(18 / (n * area(raw)))
    bodies = []
    directions = []
    for angle in 2 * np.pi * np.arange(n) / n:
        normal = np.array([np.cos(angle), np.sin(angle), 0])
        directions.append(normal)
        rotation = np.array([normal, [-normal[1], normal[0], 0], [0, 0, 1]])
        bodies.append(Surface(r * raw.triangles @ rotation))
    return bodies, directions + [a - b for a, b in combinations(directions, 2)]


def layered(case, cells):
    """Build the channel in order z, x, y. Nest spare caps behind the ends."""
    n = case.count
    g = case.floor
    h = 0.8
    length = 2.6
    patches = max(0, n - 6)
    w = np.sqrt(
        (
            18
            - min(2, n - 2) * h * length
            - min(2, max(0, n - 4)) * h * h
            - 0.28 * patches
        )
        / 2
    )
    x, y, z = np.eye(3)
    boxes = []
    x0 = max(0.5, w / 2 + g) if g > 0.1 else 0.5
    y0 = max(length, w) / 2 + g if g > 0.1 else 0.5
    for sign in (-1, 1):
        boxes.append((sign * 0.5 * z, x, y, w, w))
    for sign in (-1, 1):
        boxes.append((sign * x0 * x, y, z, length, h))
    for sign in (-1, 1):
        boxes.append((sign * y0 * y, x, z, h, h))
    for i in range(patches):
        center = (-1) ** i * (y0 + (1 + i // 2) * g) * y
        boxes.append((center, x, z, np.sqrt(0.28), np.sqrt(0.28)))
    bodies = []
    for i, (center, u, v, a, b) in enumerate(boxes[:n]):
        if case.family == "asymmetric":
            normal = np.sign(center)
            center = (
                center + 0.08 * np.sign(center) * (1 + i % 3) / 3 + 0.04 * (-1) ** i * u
            )
            # Strict gap also covers the shifted span of the larger faces.
            if g > 0.1 and i >= 2:
                center += normal * (0.08 if i < 4 else 0.16)
            if i >= 6:
                center += normal * 0.08 * (i // 2 - 2)
            if 2 <= i <= 3:
                center += normal * 0.04
        r, s = np.meshgrid(axis(a, 3 / cells), axis(b, 3 / cells), indexing="ij")
        bodies.append(triangulate(center + r[..., None] * u + s[..., None] * v))
    return bodies, []


def build(case, cells):
    if case.count not in COUNTS or case.floor not in (0.1, 1.0):
        raise ValueError("Unregistered scaling case")
    if case.family in REGULAR.values():
        return polyhedron(case, cells)
    if case.family == "concentric":
        w = np.sqrt(18 / case.count)
        t = axis(w, 3 / cells)
        a, b = np.meshgrid(t, t, indexing="ij")
        radius = max(0.5, w / 2 + case.floor)
        bodies = []
        for i in range(case.count):
            n, u, v = np.roll(np.eye(3), i // 2 % 3, axis=0)
            c = (-1) ** i * (radius + i // 6 * case.floor) * n
            bodies.append(triangulate(c + a[..., None] * u + b[..., None] * v))
        return bodies, []
    if case.family == "segments":
        return segments(case, cells)
    if case.family in ("nested", "asymmetric"):
        return layered(case, cells)
    raise ValueError(case.family)
