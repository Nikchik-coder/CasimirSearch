"""Conforming cubed-sphere charts and geometric certificates for the PEC shells."""

from dataclasses import dataclass, replace
from itertools import product

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .mesh import Surface
from .rounded_family import area, radius, sdf

H = 0.35


@dataclass(frozen=True)
class Shell:
    k: float
    side: float = 0.30
    port: float = 0.0
    gap: float = 0.0
    modes: tuple = ()
    refit: bool = False
    local: bool = False
    target: str = "cube"
    matched: bool = False
    feature: str = ""

    @property
    def kind(self):
        if self.feature:
            return {"handle": "H", "overlap": "O"}[self.feature]
        return "C" if self.gap else "B" if self.port else "A"

    def __post_init__(self):
        object.__setattr__(self, "modes", tuple(self.modes))
        radius(self.k, self.side)
        if self.target != "cube":
            from .targets import ASPECTS

            if (
                self.target not in (*ASPECTS, "needle")
                or self.kind != "A"
                or self.k != self.side / 2
                or (self.modes and self.modes[0] == "power")
            ):
                raise ValueError("Invalid target family")
        if not (0 <= self.port <= 0.23 and 0 <= self.gap <= 0.12) or (
            self.port and self.gap
        ):
            raise ValueError("Choose ports or segmentation")


def dot(x, y):
    return np.einsum("...i,...i->...", x, y)


def clearance(mesh, t):
    """Minimum distance between exterior triangles and the axis-aligned cube.

    A closest pair either includes a triangle edge or projects a supporting
    box corner to a face interior. For parallel features with overlap one
    of these two cases attains the same distance. Reject intersections by
    requiring a separating coordinate on every input triangle.
    """
    lower = np.maximum(np.maximum(mesh.min(1), -mesh.max(1)), 0.0)
    if np.any(lower.max(1) <= t):
        raise ValueError("Chart does not separate from target")
    p = mesh.reshape(-1, 3)
    best = np.linalg.norm(np.maximum(abs(p) - t, 0), axis=1).min()
    mesh = mesh[np.linalg.norm(np.maximum(lower - t, 0), axis=1) < best]
    if not len(mesh):
        return float(best)
    a, b, c = mesh.transpose(1, 0, 2)
    n = np.cross(b - a, c - a)
    n /= np.linalg.norm(n, axis=1)[:, None]
    n *= np.sign(dot(n, a))[:, None]
    corner = t * np.sign(n)
    d = dot(n, a - corner)
    p = corner + n * d[:, None]
    inside = np.logical_and.reduce(
        [
            dot(np.cross(y - x, p - x), n) * np.sign(dot(np.cross(b - a, c - a), n))
            >= -1e-14
            for x, y in ((a, b), (b, c), (c, a))
        ]
    )
    best = np.min(d[inside & (d > 0)], initial=best)
    x = mesh.reshape(-1, 3)
    delta = (np.roll(mesh, 1, axis=1) - mesh).reshape(-1, 3)
    # Each active coordinate set gives one stationary point of the
    # convex piecewise quadratic. A constant interval is attained at a
    # breakpoint, covered by one of the adjacent active sets or endpoints.
    for sign in product((-1, 0, 1), repeat=3):
        if not any(sign):
            continue
        s = np.array(sign)
        valid = np.all((s == 0) | (np.maximum(s * x, s * (x + delta)) > t), axis=1)
        if not valid.any():
            continue
        u = x[valid]
        v = delta[valid]
        w = v * (s != 0)
        q = np.clip(dot(t * s - u, w) / np.maximum(dot(w, w), 1e-30), 0.0, 1.0)
        nearest = np.maximum(abs(u + q[:, None] * v) - t, 0.0)
        best = min(best, np.sqrt(dot(nearest, nearest).min()))
    return float(best)


def topology(faces):
    vertices, i = np.unique(faces.reshape(-1, 3), axis=0, return_inverse=True)
    ids = i.reshape(-1, 3)
    pairs = np.column_stack([ids.ravel(), np.roll(ids, 1, axis=1).ravel()])
    edges, counts = np.unique(np.sort(pairs, axis=1), axis=0, return_counts=True)
    if counts.max() > 2 or len(np.unique(pairs, axis=0)) != len(pairs):
        raise ValueError("Inconsistent winding or non-manifold mesh")
    matrix = coo_matrix((np.ones(len(edges)), edges.T), shape=(len(vertices),) * 2)
    return (
        int(connected_components(matrix, directed=False, return_labels=False)),
        int((counts == 1).sum()),
        len(vertices) - len(edges) + len(faces),
    )


def chart(s, n, grade=0.0):
    """Shared outer coordinates. On a segmented patch x−|y| and x−|z| ≥ gap/√2."""
    u = np.linspace(-1, 1, n + 1)
    if grade:
        u = np.tanh(grade * u) / np.tanh(grade)
    u = np.tan(u * np.pi / 4)
    y, z = np.meshgrid(u, u, indexing="ij")
    a = s.gap / np.sqrt(2)

    def points(x):
        return np.stack([x, y * (x - a), z * (x - a)], axis=-1)

    lo = np.full_like(y, a)
    hi = np.full_like(y, 2.0)
    for _ in range(50):
        mid = (lo + hi) / 2
        keep = sdf(points(mid), s.k, s.side) < 0
        lo = np.where(keep, mid, lo)
        hi = np.where(keep, hi, mid)
    return points((lo + hi) / 2)


def grid_faces(nodes, flip=False):
    a, b, c, d = nodes[:-1, :-1], nodes[1:, :-1], nodes[1:, 1:], nodes[:-1, 1:]
    i, j = np.indices(a.shape[:2])
    # Mirror-related diagonals and consistent orientation.
    alt = ((i < len(a) // 2) ^ (j < a.shape[1] // 2)) ^ flip
    p = np.stack([a, b, c, a, c, d], axis=2)
    q = np.stack([a, b, d, b, c, d], axis=2)
    return np.where(alt[:, :, None, None], q, p).reshape(-1, 3, 3)


def assemble(s, n, flip, grade):
    if n % 2 or n < 2 or n > 18:
        raise ValueError("Expected an even shell resolution in [2,18]")
    nodes = chart(s, n, grade)
    base = grid_faces(nodes, flip)
    bodies = []
    for axis, sign in product(range(3), (-1, 1)):
        tri = base.copy()
        if axis == 2 and s.port:
            tri = (local_bore if s.local else bored)(nodes, s, n, flip)
        tri[:, :, 0] *= sign
        if sign == -1:
            tri = tri[:, ::-1]
        bodies.append(np.roll(tri, axis, axis=2))
    mesh = (
        np.round(np.array(bodies), 12)
        if not s.port
        else [np.round(v, 12) for v in bodies]
    )
    if s.feature:
        from .handles import handle, overlap

        if (
            s.gap
            or s.modes
            or s.k != 0.15
            or s.side != 0.30
            or n < 12
            or grade
            or bool(s.port) != (s.feature == "overlap")
        ):
            raise ValueError("Invalid topology pilot")
        if s.feature == "handle":
            mesh = [*mesh[:-1], handle(mesh[-1], n)]
        elif s.feature == "overlap":
            mesh.extend(overlap())
    if s.modes or s.target != "cube":
        from .radial import deform

        mesh = deform(mesh, s)
    return mesh


def build(s, n, flip=False, grade=0.0, *, unit_length=1.0):
    if not np.isfinite(unit_length) or unit_length <= 0:
        raise ValueError("Invalid physical length of chart unit")
    t = s.side / 2
    cut = s
    if s.matched:
        if not s.modes or s.feature or s.modes[0] == "power":
            raise ValueError("Expected deformed walls")
        lock = build(replace(s, modes=(), matched=False), n, flip, grade)[1]["scale"]
        cut = replace(s, port=s.port / lock, gap=s.gap / lock)
    # Match the physical cut after the mesh chord correction. The
    # fixed-parent series instead preserves the unscaled analytic cut.
    for _ in range(10):
        pieces = assemble(cut, n, flip, grade)
        mesh = np.concatenate(pieces)
        if s.target != "cube":
            from .targets import certificate

            reference = (
                np.concatenate(assemble(replace(s, modes=()), n, flip, grade))
                if s.matched
                else None
            )
            lower = certificate(mesh, s, reference)
        else:

            def lower(f, mesh=mesh):
                return clearance(mesh * f, t)

        raw = lower(1.0)
        if s.matched:
            scale = lock
            break
        scale = 1.0
        if raw < H - 1e-11 or (s.refit and raw > H + 1e-11):
            scale = brentq(
                lambda f, lower=lower: lower(f) - H,
                min(1.0, H / raw) - 1.0e-10,
                max(1.0, H / raw) + 1.0e-10,
                xtol=1.0e-12,
            )
        if not s.refit or abs(scale * (cut.gap + cut.port) - s.gap - s.port) < 1.0e-9:
            break
        cut = replace(s, gap=s.gap / scale, port=s.port / scale)
    else:
        raise ValueError("Cut refit did not converge")
    pieces = [v * scale for v in pieces]
    mesh = np.concatenate(pieces)
    count, rim, chi = topology(mesh)
    if (count, chi) != {
        "A": (1, 2),
        "B": (1, 0),
        "C": (6, 6),
        "H": (1, 0),
        "O": (3, 2),
    }[s.kind] or bool(rim) != (s.kind not in ("A", "H")):
        raise ValueError("Unexpected topology")
    a, b, c = mesh.transpose(1, 0, 2)
    size = float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2)
    distance = lower(scale)
    if size * unit_length**2 > 18 + 1e-10 or distance < H - 1e-9:
        raise ValueError("Infeasible shell")
    info = {
        "area": size,
        "parent_area": area(s.k, s.side),
        "clearance": distance,
        "chord_clearance": raw,
        "scale": scale,
        "components": count,
        "rim": rim,
        "faces": len(mesh),
        "gap": cut.gap * scale,
        "diameter": cut.port * scale,
    }
    if s.feature == "overlap":
        if np.max(abs(mesh[:-64, :, 2])) > 0.5 * scale + 1e-10:
            raise ValueError("Staggered cover separation")
        info.update(diameter=0.0, gap=0.06 * scale)
        return [
            Surface(np.concatenate(pieces[:-2])),
            Surface(pieces[-2]),
            Surface(pieces[-1]),
        ], info
    if s.port:
        # Minimum axial distance lies on an edge unless a projected
        # triangle contains the axis. Signed areas detect that case.
        v = mesh[:, :, :2]
        q = np.roll(v, 1, axis=1)
        z = v[:, :, 0] * q[:, :, 1] - v[:, :, 1] * q[:, :, 0]
        if np.any((z.min(1) > 1.0e-14) | (z.max(1) < -1.0e-14)):
            raise ValueError("Bore blocked")
        d = q - v
        f = np.clip(-dot(v, d) / np.maximum(dot(d, d), 1.0e-30), 0.0, 1.0)
        achieved = 2 * np.linalg.norm(v + f[:, :, None] * d, axis=2).min()
        if achieved < s.port - 1.0e-8:
            raise ValueError("Insufficient port")
        info["diameter"] = float(achieved)
    if s.gap:
        # Separation follows on whole triangles by convexity. A
        # mirrored witness reaches the bound for symmetric charts.
        for i, piece in enumerate(pieces):
            axis = i // 2
            signed = (1 if i % 2 else -1) * piece[:, :, axis]
            if (
                signed - abs(np.delete(piece, axis, axis=2)).max(2)
            ).min() < s.gap / np.sqrt(2) - 1.0e-8:
                raise ValueError("Gap violation")
    return [Surface(v) for v in (pieces if s.gap else [mesh])], info


def bored(nodes, s, n, flip):
    """Cylinder-conforming annulus. Its inner polygon circumscribes the requested bore."""
    ring = np.vstack([nodes[:-1, 0], nodes[-1, :-1], nodes[:0:-1, -1], nodes[0, :0:-1]])
    angle = -0.75 * np.pi + np.arange(4 * n) * np.pi / (2 * n)
    radius0 = s.port / (2 * np.cos(np.pi / (4 * n)))
    inner = radius0 * np.stack([np.cos(angle), np.sin(angle)], axis=1)
    rings = [ring]
    for f in np.linspace(0, 1, n // 2 + 1)[1:]:
        f = 1 - (1 - f) ** (1.7 if s.port < 0.08 else 1.4)
        yz = (1 - f) * ring[:, 1:] + f * inner
        rem = radius(s.k, s.side) ** 2 - np.sum(
            np.maximum(abs(yz) - s.k, 0.0) ** 2, axis=1
        )
        x = s.k + np.sqrt(np.maximum(rem, 0.0))
        rings.append(np.column_stack([x, yz]))
    nodes = np.array(rings)
    return grid_faces(
        np.concatenate([nodes, nodes[:, :1]], axis=1).transpose(1, 0, 2), flip
    )


def local_bore(nodes, s, n, flip):
    """Keep curved walls on the welded grid. Remesh just the central square."""
    m = min(3, max(2, n // 5))
    a = n // 2
    i, j = np.indices((n, n))
    mask = (i < a - m) | (i >= a + m) | (j < a - m) | (j >= a + m)
    keep = grid_faces(nodes, flip).reshape(n, n, 2, 3, 3)[mask].reshape(-1, 3, 3)
    patch = nodes[a - m : a + m + 1, a - m : a + m + 1]
    if patch[-1, -1, 1] <= s.port / (2 * np.cos(np.pi / (8 * m))):
        raise ValueError("Too few port layers")
    return np.concatenate([keep, bored(patch, s, 2 * m, flip)])
