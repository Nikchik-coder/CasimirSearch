"""Triangle geometry independent of material models and field solvers."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import BSpline


@dataclass(frozen=True)
class Surface:
    """One rigid body represented by triangles, with shape (F, 3, 3)."""

    triangles: np.ndarray

    def __post_init__(self):
        xyz = np.array(self.triangles, dtype=float, copy=True)
        if (
            xyz.ndim != 3
            or xyz.shape[1:] != (3, 3)
            or not len(xyz)
            or not np.isfinite(xyz).all()
        ):
            raise ValueError("Expected finite triangular faces")
        a, b, c = xyz.transpose(1, 0, 2)
        if np.any(np.linalg.norm(np.cross(b - a, c - a), axis=1) == 0):
            raise ValueError("Degenerate triangle")
        xyz.setflags(write=False)
        object.__setattr__(self, "triangles", xyz)

    def translated(self, offset):
        return Surface(self.triangles + offset)


def read_stl(path):
    """Read binary or ASCII STL, preserving the file's length unit."""
    raw = Path(path).read_bytes()
    if len(raw) >= 84 and len(raw) == 84 + 50 * int.from_bytes(raw[80:84], "little"):
        record = np.dtype(
            [("normal", "<f4", (3,)), ("vertices", "<f4", (3, 3)), ("attribute", "<u2")]
        )
        xyz = np.frombuffer(raw[84:], dtype=record)["vertices"]
    else:
        vertices = []
        for line in raw.decode("ascii").splitlines():
            tokens = line.split()
            if tokens and tokens[0].lower() == "vertex":
                if len(tokens) != 4:
                    raise ValueError("Malformed ASCII STL vertex")
                vertices.append(tokens[1:])
        if not vertices or len(vertices) % 3:
            raise ValueError("Incomplete ASCII STL triangles")
        xyz = np.array(vertices, dtype=float)
    return Surface(xyz.reshape(-1, 3, 3))


def spline_surface(control, cells, *, grading=0.0):
    """Sample an open clamped tensor-product B-spline on a square parameter grid."""
    control = np.asarray(control, float)
    if (
        control.ndim != 3
        or control.shape[2] != 3
        or min(control.shape[:2]) < 2
        or cells < 1
    ):
        raise ValueError(
            "Expected a grid of 3D control points and a positive cell count"
        )

    parameters = grid_axis(cells, grading)
    u, v = np.meshgrid(parameters, parameters, indexing="ij")
    return triangulate(spline_points(control, np.stack([u, v], axis=-1)))


def grid_axis(cells, grading):
    if cells < 1:
        raise ValueError("Expected a positive cell count")
    if not np.isfinite(grading) or not 0 <= grading <= 3:
        raise ValueError("Grading must lie between 0 and 3")
    parameters = np.linspace(0, 1, cells + 1)
    if grading > 0:
        parameters = (
            1 + np.sinh(grading * (2 * parameters - 1)) / np.sinh(grading)
        ) / 2

    return parameters


def triangulate(p):
    """Split a rectangular array of Cartesian points along consistent diagonals."""
    a, b, c, d = p[:-1, :-1], p[1:, :-1], p[1:, 1:], p[:-1, 1:]
    return Surface(np.stack([a, b, c, a, c, d], axis=2).reshape(-1, 3, 3))


def spline_points(control, parameters):
    """Sample an open clamped spline at arbitrary paired (u,v) coordinates."""
    control = np.asarray(control, float)

    def basis(n, t):
        k = min(3, n - 1)
        knots = np.r_[np.zeros(k), np.linspace(0, 1, n - k + 1), np.ones(k)]
        return BSpline(knots, np.eye(n), k)(t)

    return np.einsum(
        "...i,...j,ijc->...c",
        basis(control.shape[0], parameters[..., 0]),
        basis(control.shape[1], parameters[..., 1]),
        control,
    )


def square(width, z, cells, *, grading=0.0):
    if width <= 0:
        raise ValueError("Plate width must be positive")
    x = np.array([-width, width]) / 2
    return spline_surface([[[u, v, z] for v in x] for u in x], cells, grading=grading)


def _overlap(a, b):
    # Separating axes for two triangles, including the coplanar case.
    u = np.roll(a, 1, axis=0) - a
    v = np.roll(b, 1, axis=0) - b
    n, m = np.cross(u[0], u[1]), np.cross(v[0], v[1])
    axes = np.vstack(
        [n, m, np.cross(n, u), np.cross(m, v), np.cross(u[:, None], v).reshape(-1, 3)]
    )
    x, y = axes @ a.T, axes @ b.T
    return not np.any((x.max(1) < y.min(1)) | (y.max(1) < x.min(1)))


def _check_probes(triangles, probes):
    a, b, c = triangles.transpose(1, 0, 2)
    u, v = b - a, c - a
    cross = np.cross(u, v)
    norm = np.linalg.norm(cross, axis=1)
    normal = cross / norm[:, None]
    scale = np.max(np.ptp(triangles.reshape(-1, 3), axis=0))
    # Restrict all point-versus-face work to intersecting bounding boxes.
    margin = 1e-10 * scale
    active = (
        (probes >= triangles.min((0, 1)) - margin)
        & (probes <= triangles.max((0, 1)) + margin)
    ).all(1)
    for p in probes[active]:
        near = np.abs(((p - a) * normal).sum(axis=1)) <= 1e-10 * scale
        if not near.any():
            continue
        r = p - a[near]
        x = (np.cross(r, v[near]) * normal[near]).sum(axis=1) / norm[near]
        y = (np.cross(u[near], r) * normal[near]).sum(axis=1) / norm[near]
        if np.any((x >= -1e-10) & (y >= -1e-10) & (x + y <= 1 + 1e-10)):
            raise ValueError("Probe on a conducting surface")


def validate_scene(bodies, probes, *, max_faces=1280, max_probes=4096):
    """Bound the dense model and reject touching bodies and on-surface probes."""
    if not bodies or sum(len(b.triangles) for b in bodies) > max_faces:
        raise ValueError(f"Expected 1 to {max_faces} total triangles")
    if (
        probes.ndim != 2
        or probes.shape[1] != 3
        or not 1 <= len(probes) <= max_probes
        or not np.isfinite(probes).all()
    ):
        raise ValueError(f"Expected 1 to {max_probes} finite vacuum probes")
    for i, body in enumerate(bodies):
        # For a large regular grid first certify the entire bounding cube.
        # Fall back to the point test when the box contains a boundary.
        if len(probes) > 4096:
            try:
                check_cube_clearance(
                    [body],
                    (probes.max(0) + probes.min(0)) / 2,
                    np.ptp(probes, axis=0).max(),
                )
            except ValueError:
                _check_probes(body.triangles, probes)
        else:
            _check_probes(body.triangles, probes)
        for other in bodies[:i]:
            xyz = other.triangles
            lo, hi = xyz.min(1), xyz.max(1)
            if np.any(body.triangles.min((0, 1)) > hi.max(0)) or np.any(
                body.triangles.max((0, 1)) < lo.min(0)
            ):
                continue
            for face in body.triangles:
                near = ((lo <= face.max(0)) & (hi >= face.min(0))).all(1)
                if any(_overlap(face, t) for t in xyz[near]):
                    raise ValueError("Conductors must be disjoint")


def spherical_shell(radius, level):
    """Icosphere with 20 * 4**level faces centered at the origin."""
    from scipy.spatial import ConvexHull

    if not np.isfinite(radius) or radius <= 0 or not 0 <= level <= 3:
        raise ValueError("Invalid sphere radius or subdivision level")
    phi = (1 + np.sqrt(5)) / 2
    vertices = np.array(
        [
            np.roll([0.0, i, j * phi], k)
            for i in (-1, 1)
            for j in (-1, 1)
            for k in range(3)
        ]
    )
    for step in range(level + 1):
        vertices /= np.linalg.norm(vertices, axis=1)[:, None]
        xyz = vertices[ConvexHull(vertices).simplices]
        if step < level:
            mid = (xyz + np.roll(xyz, 1, axis=1)) / 2
            vertices = np.unique(np.vstack((vertices, mid.reshape(-1, 3))), axis=0)
    return Surface(radius * xyz)


def check_cube_clearance(bodies, center, extent):
    """Reject triangles touching a target cube, including between sample points."""
    half = extent / 2
    cartesian = np.eye(3)
    for surface in bodies:
        for face in surface.triangles - center:
            if np.any((face.min(0) > half) | (face.max(0) < -half)):
                continue
            edges = face - np.roll(face, 1, axis=0)
            normal = np.cross(edges[0], edges[1])
            axes = np.vstack(
                [normal, np.cross(edges[:, None], cartesian).reshape(-1, 3)]
            )
            limit = half * np.abs(axes).sum(1)
            projected = axes @ face.T
            if not np.any((projected.min(1) > limit) | (projected.max(1) < -limit)):
                raise ValueError("A conducting surface intersects the target cube")
