"""Solid, opened shell and torus targets with whole-triangle clearance checks."""

from itertools import product

import numpy as np
from numpy.polynomial.legendre import leggauss

from .mesh import Surface, spherical_shell
from .offset_charts import ring_target
from .radial import unit
from .shell import grid_faces, topology
from .trace_currents import facets, torus

H, V = 0.35, 0.027
SOLIDS = {
    # Equatorial to polar radii, linear taper with normalized height
    "long8": (1 / 8, 0),
    "long18": (1 / 18, 0),
    "long32": (1 / 32, 0),
    "disc8": (8, 0),
    "disc24": (24, 0),
    "disc48": (48, 0),
    "pear": (1, 0.46),
    "drop": (0.22, 0.46),
    "skew": (4, 0.46),
}
BOXES = {"softbox": (1.0, 1.0, 1.0, 0.25), "blade": (5.0, 1.0, 0.32, 0.22)}
BOWLS = {"bowl36": 36, "bowl50": 50, "bowl70": 70, "bowl95": 95, "bowl120": 120}
RINGS = {"tight": 0.445, "wide": 0.92}


def profile(ratio, taper, n, grid):
    """Meridian and volume samples of a tapered ellipsoid of revolution."""
    if abs(taper) > 0.46 or ratio <= 0:
        raise ValueError("Nonconvex profile")
    b = np.cbrt(V / (4 * np.pi / 3 * ratio**2 * (1 + taper**2 / 5)))
    a = b * ratio

    def meridian(t):
        u, v = np.sin(t), np.cos(t)
        p = np.column_stack([a * u * (1 + taper * v), b * v])
        normal = unit(np.column_stack([b * u, a * (v + taper * np.cos(2 * t))]))
        return p, normal

    # Allocate points by offset arc length.
    t = np.linspace(0, np.pi, 8193)
    p, m = meridian(t)
    arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p + H * m, axis=0), axis=1))]
    angles = np.interp(np.linspace(0, arc[-1], n + 1), arc, t)
    p, m = meridian(angles)
    normal = meridian((angles[:-1] + angles[1:]) / 2)[1]
    contact = meridian((angles[:-1] + angles[1:]) / 2)[0]
    az = 2 * n

    def build(h):
        curve = p + h * m

        def gap(q):
            return ((q * np.array([np.cos(np.pi / az), 1]) - contact) * normal).sum(1)

        return curve, min(gap(curve[:-1]).min(), gap(curve[1:]).min())

    x, w = leggauss(grid * (4 if ratio < 0.1 else 2 if ratio < 0.2 else 1))
    y, v = leggauss(2 if ratio < 0.2 else max(2, grid // 2))
    z, r, phi = np.meshgrid(
        x, np.sqrt((1 + y) / 2), np.pi * np.arange(2 * grid) / grid, indexing="ij"
    )
    radius = a * r * np.sqrt(1 - z * z) * (1 + taper * z)
    probes = np.stack([radius * np.cos(phi), radius * np.sin(phi), b * z], axis=-1)
    weights = w[:, None, None] * v[None, :, None] * (1 - z * z) * (1 + taper * z) ** 2
    return *revolve(build, az), probes.reshape(-1, 3), (weights / weights.sum()).ravel()


def revolve(build, az, minimum_gap=H):
    """Closed surface from one pole to the other. The last dimension is z."""
    h = minimum_gap
    for _ in range(20):
        curve, lower = build(h)
        if lower >= minimum_gap:
            break
        h += (minimum_gap - lower) * 1.03 + 1e-10
    else:
        raise ArithmeticError("Clearance correction")
    if min(curve[1:-1, 0]) <= 0 or max(abs(curve[[0, -1], 0])) > 1e-10:
        raise ValueError("Axis crossing")
    t = np.arange(az) * 2 * np.pi / az
    mesh = curve[:, 0, None, None] * np.stack(
        [np.cos(t), np.sin(t), np.zeros_like(t)], axis=-1
    )
    mesh[:, :, 2] = curve[:, 1, None]
    mesh[[0, -1], :, :2] = 0
    a, b = mesh[:-1], mesh[1:]
    c, d = np.roll(b, -1, axis=1), np.roll(a, -1, axis=1)
    tri = np.concatenate(
        [np.stack([a, b, c], axis=2)[:-1], np.stack([a, c, d], axis=2)[1:]]
    )
    return Surface(tri.reshape(-1, 3, 3)), float(lower)


def layer_grid(c, d, angle, grid):
    x, w = leggauss(grid)
    z = (x + 1) * (1 + np.cos(angle)) / 2 - 1
    r, v = leggauss(2)
    r = c + (r + 1) * (d - c) / 2
    y, phi, t = np.meshgrid(z, np.pi * np.arange(2 * grid) / grid, r, indexing="ij")
    s = t * np.sqrt(1 - y * y)
    p = np.stack([s * np.cos(phi), s * np.sin(phi), t * y], axis=-1)
    weights = w[:, None, None] * v[None, None, :] * t**2
    return p.reshape(-1, 3), (weights / weights.sum()).ravel()


def bowl(degrees, n, grid, shift=0, *, gap=H):
    """Hollow layer with a missing polar cap. Positive shift recesses the inner pole."""
    c = 0.70
    alpha = np.deg2rad(degrees)
    d = np.cbrt(c**3 + 3 * V / (2 * np.pi * (1 + np.cos(alpha))))
    er = np.array([np.sin(alpha), np.cos(alpha)])
    et = np.array([np.cos(alpha), -np.sin(alpha)])
    az = 2 * n

    def rays(x):
        return np.stack([np.sin(x), np.cos(x)], axis=-1)

    def build(h):
        # Traverse from south outer pole over the cut rim to south inner pole.
        outer = (d + h) * rays(np.linspace(np.pi, alpha, n + 1))
        t = np.linspace(0, np.pi, n + 1)
        center = np.where((t < np.pi / 2)[:, None], d, c) * er
        lip = center + h * (np.cos(t)[:, None] * er - np.sin(t)[:, None] * et)
        # Bridge the short thickness of the target at the lip with one chord.
        t = np.linspace(alpha, np.pi, n // 2 + 1)
        base = (c - h) * rays(t)
        moved = (
            base - shift * np.maximum(0, -np.cos(t))[:, None] ** 2 * rays(t)
            if alpha < np.pi / 2
            else base
        )
        path = np.vstack([outer, lip[1:-1], moved])

        def minimum(curve):
            # For each point on the chord the true cylindrical radius differs
            # from the linear interpolation by <= (1-cos(pi/az))*max(rho).
            step = curve[1:] - curve[:-1]
            y = curve[:-1, None] + np.linspace(0, 1, 257)[None, :, None] * step[:, None]
            length = np.linalg.norm(y, axis=2)
            along = np.clip(y @ er, c, d)
            dist = np.where(
                y @ et >= 0,
                abs(length - length.clip(c, d)),
                np.linalg.norm(y - along[..., None] * er, axis=2),
            )
            loss = np.linalg.norm(step, axis=1) / 512 + (
                1 - np.cos(np.pi / az)
            ) * np.maximum(curve[1:, 0], curve[:-1, 0])
            return float(np.min(dist.min(1) - loss))

        # Lock the padding to that of the undeformed parent.
        ref = minimum(np.vstack([outer, lip[1:-1], base]))
        if shift and ref >= gap and minimum(path) < gap:
            raise ValueError("Recess violates clearance")
        return path, min(ref, minimum(path)) if ref >= gap else ref

    wall, lower = revolve(build, az, gap)
    return Surface(wall.triangles[:, ::-1]), lower, *layer_grid(c, d, alpha, grid)


def rounded_box(parameters, n, grid):
    a = np.array(parameters[:3])
    h = parameters[3]
    scale = np.cbrt(
        V
        / (
            8 * np.prod(a)
            + 8 * h * (a @ np.roll(a, 1))
            + 2 * np.pi * h * h * a.sum()
            + 4 * np.pi * h**3 / 3
        )
    )
    a, h = a * scale, h * scale
    x = np.tan(np.linspace(-np.pi / 4, np.pi / 4, n + 1))
    y, z = np.meshgrid(x, x, indexing="ij")

    def normal(u):
        lo, hi = np.zeros(len(u)), np.full(len(u), np.linalg.norm(a) + h + H)
        for _ in range(48):
            mid = (lo + hi) / 2
            large = (
                np.linalg.norm(np.maximum(abs(u) * mid[:, None] - a, 0), axis=1) > h + H
            )
            lo, hi = np.where(large, lo, mid), np.where(large, mid, hi)
        p = u * hi[:, None]
        return p, unit(p - p.clip(-a, a))

    pieces = []
    for axis, sign in product(range(3), (-1, 1)):
        directions = np.roll(
            np.stack([sign * np.ones_like(y), y, z], axis=-1), axis, axis=-1
        )
        p = normal(unit(directions.reshape(-1, 3)))[0]
        tri = grid_faces(p.reshape(directions.shape))
        pieces.append(tri if sign == 1 else tri[:, ::-1])
    tri = np.concatenate(pieces).round(12)
    _, m = normal(unit(tri.mean(1)))
    span = np.einsum("ni,nji->nj", m, tri).min(1)
    support = abs(m) @ a + h
    factor = ((support + H + 1e-10) / span).max()
    # Disjoint core, six slabs, twelve quarter cylinders and eight octants.
    g, w = leggauss(grid)
    s, v = leggauss(max(2, grid // 2))
    pts = []
    weights = []

    def add(p, wt):
        pts.append(p.reshape(-1, 3))
        weights.append(wt.ravel())

    add(
        np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1) * a,
        np.einsum("i,j,k->ijk", w, w, w) * np.prod(a),
    )
    for j in range(3):
        k, l = (j + 1) % 3, (j + 2) % 3
        u, b, c = np.meshgrid(g, s, s, indexing="ij")
        weight = np.einsum("i,j,k->ijk", w, v, v)
        for sign in (-1, 1):
            p = np.stack([u * a[j], b * a[k], sign * (a[l] + h * (c + 1) / 2)], axis=-1)
            add(np.roll(p, j, axis=-1), weight * a[j] * a[k] * h / 2)
            for other in (-1, 1):
                r = h * np.sqrt((1 + b) / 2)
                t = np.pi * (1 + c) / 4
                p = np.stack(
                    [
                        u * a[j],
                        sign * (a[k] + r * np.cos(t)),
                        other * (a[l] + r * np.sin(t)),
                    ],
                    axis=-1,
                )
                add(np.roll(p, j, axis=-1), weight * a[j] * h * h * np.pi / 16)
    u, b, c = np.meshgrid(s, s, s, indexing="ij")
    r = h * np.cbrt((1 + u) / 2)
    t = (1 + c) * np.pi / 4
    z = (1 + b) / 2
    y = r * np.sqrt(1 - z * z)
    for sign in product((-1, 1), repeat=3):
        add(
            (a + np.stack([y * np.cos(t), y * np.sin(t), r * z], axis=-1)) * sign,
            np.einsum("i,j,k->ijk", v, v, v) * np.pi * h**3 / 48,
        )
    return (
        Surface(tri * factor),
        float((span * factor - support).min()),
        np.vstack(pts),
        np.concatenate(weights) / V,
    )


def scene(name, n, grid, shift=0):
    if shift and (name not in BOWLS or BOWLS[name] >= 90 or not 0 <= shift <= 0.08):
        raise ValueError("Invalid southern cap")
    if name in SOLIDS:
        data = profile(*SOLIDS[name], n, grid)
    elif name in BOXES:
        data = rounded_box(BOXES[name], n, grid)
    elif name in RINGS:
        major = RINGS[name]
        r = np.sqrt(V / (2 * np.pi**2 * major))
        data = torus(major, r + H, n), H, *ring_target(grid, major, r)
    else:
        data = bowl(BOWLS[name], n, grid, shift)
    wall, lower, pts, wt = data
    if (
        topology(wall.triangles) != (1, 0, 0 if name in RINGS else 2)
        or lower < H
        or facets([wall]).area.sum() > 18
    ):
        raise ValueError("Infeasible enclosure")
    if not np.isclose(wt.sum(), 1.0) or np.any(wt <= 0):
        raise ValueError("Invalid target rule")
    return [wall], lower, pts, wt


def nested_mesh(a, R, level):
    def oriented(r, direction):
        xyz = spherical_shell(r, level).triangles.copy()
        ids = np.linalg.det(xyz) * direction < 0
        xyz[ids] = xyz[ids, ::-1]
        return xyz

    xyz = oriented(R, 1)
    plane = abs((facets([Surface(xyz)]).normal * xyz[:, 0]).sum(1))
    bodies = [Surface(xyz * (R / plane.min()) * (1 + 1e-13))]
    if a:
        bodies.append(Surface(oriented(a, -1)))
    return bodies
