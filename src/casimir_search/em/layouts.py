"""Fixed-area open PEC boundaries around a common 0.30 cube. All lengths in L."""

from dataclasses import dataclass
from itertools import combinations

import numpy as np

from casimir_search.quadrature import rule

from .design import spline_pair
from .mesh import Surface, grid_axis, triangulate

COUNTS = {
    "dish": (2,),
    "walls": (3, 4),
    "triangle": (3,),
    "box": (4, 5),
    "cube": (6,),
    "shell": tuple(range(4, 13)),
    "stack": (3, 4, 5, 6),
    "frame": (2, 3, 4, 5, 6),
}


@dataclass(frozen=True)
class Layout:
    family: str
    count: int
    # Physical, family-specific parameters. The exact Phase 4 net is optional.
    params: tuple[float, ...]
    nets: tuple = ()

    def __post_init__(self):
        if self.family == "spline":
            if self.count != 2 or not self.nets or self.params:
                raise ValueError("Expected two control nets")
        elif self.family == "channel":
            if self.count not in (4, 5, 6) or self.nets:
                raise ValueError("Expected 4 to 6 independent faces")
        elif self.count not in COUNTS[self.family] or self.nets:
            raise ValueError("Invalid body count")
        if not np.isfinite(self.params).all():
            raise ValueError("Nonfinite parameters")


def _rectangle(origin, u, v, pitch, *, edge=False):
    def axis(vec):
        t = np.linspace(-0.5, 0.5, max(2, round(np.linalg.norm(vec) / pitch)) + 1)
        return t + 0.30 * np.sin(2 * np.pi * t) / (2 * np.pi) if edge else t

    x, y = np.meshgrid(axis(u), axis(v), indexing="ij")
    return triangulate(origin + x[..., None] * u + y[..., None] * v)


def _dish(area, sign, depth, width, q, offset, pitch, mode):
    # Height d(1-t)^3 [1+(3-q)t], t=(r/w)^2. Compact, monotone for 0<=q<=4.
    t, weights = rule(36, 0, 1)
    slope = -2 * depth / width * np.sqrt(t) * (1 - t) ** 2 * (q + 4 * (3 - q) * t)
    extra = np.pi * width**2 * (weights @ (np.hypot(1, slope) - 1))
    span = np.sqrt(area - extra)
    if not (0 <= q <= 4 and 0 <= depth <= 0.3 and 0 < width <= span / 2 - abs(offset)):
        raise ValueError("Invalid compact profile")
    cells = 2 * round(np.sqrt(area) / (2 * pitch))

    def height(r):
        t = np.minimum((r / width) ** 2, 1.0)
        return depth * (1 - t) ** 3 * (1 + (3 - q) * t)

    axis = span * (grid_axis(cells, 0 if mode == "uniform" else 1.6) - 0.5)
    if mode == "adaptive" and depth:
        # Redistribute intervals using the interpolation error of a pilot
        # cross section. A bounded monitor avoids narrow slivers at the rim.
        sample = np.linspace(-span / 2, span / 2, 257)
        h = height(sample - offset)
        k = abs(np.gradient(np.gradient(h, sample), sample))
        monitor = 1 + np.minimum(1.25, np.sqrt(k))
        mass = np.r_[0, np.cumsum(monitor[1:] + monitor[:-1])]
        axis = np.interp(np.linspace(0, mass[-1], cells + 1), mass, sample)
    x, y = np.meshgrid(axis, axis, indexing="ij")
    z = sign * (0.5 + height(np.hypot(x - offset, y - offset)))
    return triangulate(np.stack((x, y, z), axis=-1))


def _dishes(layout, pitch, mode):
    d, w, q, f, offset, y_length, x0, x1 = layout.params
    if not 0 <= f <= 1 or not 0 < y_length <= 3 or min(x0, x1) < 0.5:
        raise ValueError("Invalid walls or split")
    height = 0.76
    area = (18 - (layout.count - 2) * height * y_length) / 2
    for sign, share in ((-1, 1 - f), (1, f)):
        yield _dish(area, sign, d * share, w, q, offset, pitch, mode)
    for x in (-x0, x1)[: layout.count - 2]:
        yield _rectangle(
            [x, 0, 0], np.array([0, y_length, 0]), np.array([0, 0, height]), pitch
        )


def _channel(layout, pitch, mode):
    """Fixed-area control with variable side-wall height and optional end caps."""
    gap, length, x = layout.params
    edge = mode == "adaptive"
    if not (0.1 <= gap <= 0.35 and 1 <= length <= 3 and x >= 0.5):
        raise ValueError("Invalid channel dimensions")
    height = 1 - 2 * gap
    width = np.sqrt((18 - 2 * height * length - (layout.count - 4) * height**2) / 2)
    for z in (-0.5, 0.5):
        yield _rectangle(
            [0, 0, z],
            np.array([width, 0, 0]),
            np.array([0, width, 0]),
            pitch,
            edge=edge,
        )
    vertical = np.array([0, 0, height])
    for side in (-x, x):
        yield _rectangle(
            [side, 0, 0], np.array([0, length, 0]), vertical, pitch, edge=edge
        )
    for y in (-0.5, 0.5)[: layout.count - 4]:
        yield _rectangle(
            [0, y, 0], np.array([height, 0, 0]), vertical, pitch, edge=edge
        )


def _boxes(layout, pitch):
    dx, dy, dz = layout.params
    length = np.sqrt(18 / layout.count)
    if min(dx, dy, dz) < 0.1:
        raise ValueError("Insufficient rim spacing")
    if layout.family == "cube" and not dx == dy == dz:
        raise ValueError("Unequal cube offsets")
    for i, sign in [(2, -1), (2, 1), (0, -1), (0, 1), (1, -1), (1, 1)][: layout.count]:
        n, u, v = np.roll(np.eye(3), -i, axis=0)
        yield _rectangle(
            sign * (length / 2 + layout.params[i]) * n, length * u, length * v, pitch
        )


def _triangle(layout, pitch):
    radius, margin, angle = layout.params
    if radius < 0.35 + 0.15 * np.sqrt(2) or not 0.1 <= margin < radius:
        raise ValueError("Triangle clearance or rim spacing")
    length = 2 * np.sqrt(3) * (radius - margin)
    for phi in angle + np.arange(3) * (2 * np.pi / 3):
        n = np.array([np.cos(phi), np.sin(phi), 0])
        yield _rectangle(
            radius * n,
            length * np.cross([0, 0, 1], n),
            np.array([0, 0, 6 / length]),
            pitch,
        )


def _shell(layout, pitch):
    latitude, fill, angle = layout.params
    if not 0.65 <= latitude <= 1.0 or not 0.5 <= fill <= 0.7:
        raise ValueError("Invalid angular patches")
    radius = np.sqrt(18 / (4 * np.pi * fill * np.sin(latitude)))
    half = np.pi * fill / layout.count

    def axis(a):
        return np.linspace(-a, a, max(2, round(2 * a * radius / pitch)) + 1)

    lon, lat = np.meshgrid(axis(half), axis(latitude), indexing="ij")
    for phi in angle + np.arange(layout.count) * (2 * np.pi / layout.count):
        yield triangulate(
            radius
            * np.stack(
                [
                    np.cos(lat) * np.cos(lon + phi),
                    np.cos(lat) * np.sin(lon + phi),
                    np.sin(lat),
                ],
                axis=-1,
            )
        )


def _layers(layout, pitch):
    gap, hole, shift = layout.params
    if (
        gap < 0.1
        or not 0 <= shift <= 0.4
        or not (hole == 0 if layout.family == "stack" else 0.25 <= hole <= 1)
    ):
        raise ValueError("Invalid layers")
    span = np.sqrt(18 / layout.count + hole**2)
    if hole:
        outside = np.linspace(
            hole / 2, span / 2, max(2, round((span - hole) / (2 * pitch))) + 1
        )
        inside = np.linspace(-hole / 2, hole / 2, max(2, round(hole / pitch)) + 1)
        axis = np.r_[-outside[:0:-1], inside, outside[1:]]
    else:
        axis = np.linspace(-span / 2, span / 2, 2 * round(span / (2 * pitch)) + 1)
    x, y = np.meshgrid(axis, axis, indexing="ij")
    xyz = triangulate(np.stack([x, y, np.zeros_like(x)], axis=-1)).triangles
    if hole:
        xyz = xyz[(np.abs(xyz.mean(1)[:, :2]) >= hole / 2).any(1)]
    for i in range(layout.count):
        sign = (-1) ** (1 + i % 2)
        yield Surface(xyz + [shift * sign, 0, sign * (0.5 + gap * (i // 2))])


def boundaries(layout, cells, mode="graded", flip=False):
    """Match nominal area per element. Derive a conforming mesh for every body."""
    if mode not in ("uniform", "graded", "adaptive") or cells < 6:
        raise ValueError("Invalid meshing rule")
    pitch = 3 / cells
    if layout.family == "spline":
        bodies = [
            s.mesh(cells, 0 if mode == "uniform" else 1.6)
            for s in spline_pair(layout.nets)
        ]
    elif layout.family == "channel":
        bodies = list(_channel(layout, pitch, mode))
    elif layout.family in ("dish", "walls"):
        bodies = list(_dishes(layout, pitch, mode))
    else:
        build = {
            "triangle": _triangle,
            "box": _boxes,
            "cube": _boxes,
            "shell": _shell,
            "frame": _layers,
            "stack": _layers,
        }
        bodies = list(build[layout.family](layout, pitch))
    if flip:
        bodies = [
            Surface(
                b.triangles.reshape(-1, 6, 3)[:, [0, 1, 5, 1, 2, 5]].reshape(-1, 3, 3)
            )
            for b in bodies
        ]
    return bodies


def certify(layout, bodies):
    """Separating planes give conservative bounds on *entire* facets."""
    if len(bodies) != layout.count:
        raise ValueError("Missing surface")
    points = [b.triangles.reshape(-1, 3) for b in bodies]
    normals = list(np.eye(3))
    if layout.family in ("shell", "triangle"):
        angle = layout.params[-1]
        theta = angle + np.arange(layout.count) * (2 * np.pi / layout.count)
        radial = np.column_stack([np.cos(theta), np.sin(theta), np.zeros_like(theta)])
        normals.extend(radial)
        normals.extend(
            (a - b) / np.linalg.norm(a - b) for a, b in combinations(radial, 2)
        )
    axes = np.array(normals).T
    ranges = [(p @ axes).reshape(-1, len(normals)) for p in points]
    bounds = [(r.min(0), r.max(0)) for r in ranges]

    def distance(a, b):
        return float(np.maximum(a[0] - b[1], b[0] - a[1]).max())

    half = 0.15 * np.abs(axes).sum(0)
    clearance = min(distance(b, (-half, half)) for b in bounds)
    gap = min(distance(a, b) for a, b in combinations(bounds, 2))
    floor = 1 if layout.count == 2 else 0.10
    if clearance < 0.35 - 1e-12 or gap < floor - 1e-12:
        raise ValueError(f"Insufficient clearance {clearance} or separation {gap}")
    a, b, c = np.concatenate([body.triangles for body in bodies]).transpose(1, 0, 2)
    area = float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2)
    return {
        "faces": len(a),
        "mesh_area": area,
        "clearance_bound": clearance,
        "gap_bound": gap,
    }
