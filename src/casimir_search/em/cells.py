"""Polyhedral voids and repeatable finite clusters, independent of any field model."""

from functools import lru_cache
from itertools import permutations, product

import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection

from .counts import REGULAR, _normals
from .mesh import Surface, spherical_shell
from .radial import unit

NAMES = (
    *REGULAR.values(),
    "truncated-octahedron",
    "rhombic-dodecahedron",
    "hex-prism",
    "tri-prism",
    "cuboctahedron",
    "geodesic",
    "dent",
)
FOAMS = (
    "simple",
    "hex",
    "fcc",
    "bcc",
    "kelvin",
    "a15",
    "disorder",
    "tet-oct",
    "spheres",
    "rounded",
)
FCC = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]])
BCC = np.array([[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]])


def planes(vertices):
    h = ConvexHull(vertices)
    return h.equations[np.unique(h.equations.round(8), axis=0, return_index=True)[1]]


def polytope(eq):
    if np.max(eq[:, 3]) >= 0:
        raise ValueError("Origin must be interior")
    return np.unique(
        HalfspaceIntersection(eq, np.zeros(3)).intersections.round(12), axis=0
    )


@lru_cache(None)
def motif(name):
    """Translations (rows), and pairs of site and relative vertices. Flat-face foams."""
    basis = np.eye(3)
    if name == "tet-oct":
        # Delaunay holes of the FCC packing, 8 tetrahedra and 4 octahedra.
        points = np.vstack([FCC + i for i in product(range(-1, 2), repeat=3)])
        sites = np.vstack([list(product([0.25, 0.75], repeat=3)), (FCC + 0.5) % 1])

        def nearest(s):
            d = np.linalg.norm(points - s, axis=1)
            return points[np.isclose(d, d.min())] - s

        return basis, [(s, nearest(s)) for s in sites]
    if name == "hex":
        basis[1] = [0.5, np.sqrt(0.75), 0]
    if name in ("simple", "hex", "rounded"):
        sites = np.zeros((1, 3))
    elif name in ("fcc", "spheres"):
        sites = FCC
    elif name in ("bcc", "kelvin"):
        sites = BCC
    elif name == "a15":
        sites = np.vstack(
            [BCC, [np.roll([0, 0.5, i], j) for i in (0.25, 0.75) for j in range(3)]]
        )
    elif name == "disorder":
        sites = (FCC + np.random.default_rng(411).uniform(-0.085, 0.085, FCC.shape)) % 1
    else:
        raise ValueError(name)
    grid = np.vstack(
        [sites + i @ basis for i in np.array(list(product(range(-1, 2), repeat=3)))]
    )
    cells = []
    for s in sites:
        if name == "spheres":
            v = np.unique(
                spherical_shell(np.sqrt(2) / 4, 2).triangles.reshape(-1, 3), axis=0
            )
        elif name == "rounded":
            v = np.unique(
                boundary(vertices("cube"), 0.35, 9)[0].triangles.reshape(-1, 3), axis=0
            )
            v = v / (2 * abs(v).max())
        else:
            d = grid - s
            d = d[np.linalg.norm(d, axis=1) > 1.0e-8]
            v = polytope(np.column_stack([d, -0.5 * (d * d).sum(1)]))
        cells.append((s, v))
    return basis, cells


def array(name, dims, fill=1.0):
    """Lazy translation of a finite patch of whole motifs. fill is linear shrinkage."""
    if len(dims) != 3 or min(dims) < 1 or not 0 < fill <= 1:
        raise ValueError("Invalid repeat or scale")
    basis, cells = motif(name)
    for i in product(*(range(d) for d in dims)):
        for s, v in cells:
            yield i @ basis + s, v * fill


def vertices(name):
    """Convex seed with central inball of radius 1/2."""
    if name in REGULAR.values():
        u = unit(_normals(next(k for k, v in REGULAR.items() if v == name)))
        return polytope(np.column_stack([u, np.full(len(u), -0.5)]))
    if name.startswith(("a15", "disorder")):
        v = motif(name[:-1])[1][int(name[-1])][1]
    elif name in ("truncated-octahedron", "rhombic-dodecahedron"):
        v = motif("bcc" if name.startswith("truncated") else "fcc")[1][0][1]
    elif name in ("tri-prism", "hex-prism"):
        n = 3 if name.startswith("tri") else 6
        v = np.array(
            [
                [np.cos(a), np.sin(a), z * np.cos(np.pi / n)]
                for a in 2 * np.pi * np.arange(n) / n
                for z in (-1, 1)
            ]
        )
    elif name == "geodesic":
        v = np.unique(spherical_shell(1, 1).triangles.reshape(-1, 3), axis=0)
    elif name == "cuboctahedron":
        v = np.unique(
            [p for i, j in product((-1, 1), repeat=2) for p in permutations([0, i, j])],
            axis=0,
        )
    else:
        raise ValueError(name)
    return v / (-2 * planes(v)[:, 3].max())


def fan(v):
    out = []
    for e in planes(v):
        face = v[abs(v @ e[:3] + e[3]) < 1e-9]
        if len(face) == 3:
            out.append(face)
            continue
        x = face.mean(0)
        d = face - x
        face = face[np.argsort(np.arctan2(d @ np.cross(e[:3], d[0]), d @ d[0]))]
        out.extend([[x, a, b] for a, b in zip(face, np.roll(face, 1, axis=0))])
    return np.array(out)


def refine(tri, n):
    if n < 1:
        raise ValueError("Invalid subdivision")
    blocks = []
    for i in range(n):
        for j in range(n - i):
            blocks.append([(i, j), (i + 1, j), (i, j + 1)])
            if i + j < n - 1:
                blocks.append([(i + 1, j), (i, j + 1), (i + 1, j + 1)])
    ij = np.array(blocks)
    bary = np.concatenate([n - ij.sum(2, keepdims=True), ij], axis=2)
    return (np.einsum("ijk,lkm->iljm", bary, tri) / n).reshape(-1, 3, 3).round(11) + 0.0


def volume(t):
    """Volume by cones. Requires a closed surface star-shaped around the origin."""
    return float(np.abs(np.linalg.det(t)).sum() / 6)


def boundary(v, r, n):
    """Target .3 v. Sharp uses v. Otherwise shift planes by .35-r and add a ball of radius r.
    Approximate the support intersection on an icosphere. For each whole
    chord triangle, one witness plane bounds its gap to the target.
    """
    if not 0 <= r <= 0.35:
        raise ValueError("Invalid rounding radius")
    eq = planes(v * 0.3)
    eq[:, 3] -= 0.35 - r
    core = polytope(eq)
    if not r:
        base = fan(v)
        t = refine(base, max(1, int(np.sqrt(20 * n * n / len(base)))))
        return Surface(t), 1.0
    rays = unit(refine(spherical_shell(1, 0).triangles, n))
    q, indices = np.unique(rays.reshape(-1, 3), axis=0, return_inverse=True)
    normals = np.vstack(
        [eq[:, :3], np.unique(spherical_shell(1, 3).triangles.reshape(-1, 3), axis=0)]
    )
    supports = (normals @ core.T).max(1) + r
    rad = 1 / ((q @ normals.T) / supports).max(1)
    t = (q * rad[:, None])[indices.ravel()].reshape(-1, 3, 3)
    # Choose the least dilation satisfying a witness for every facet.
    required = (normals @ (0.3 * v).T).max(1) + 0.35
    scale = 1.0
    for block in np.array_split(t, 1 + len(t) // 200):
        span = np.minimum.reduce([block[:, i] @ normals.T for i in range(3)])
        nn = unit(np.cross(block[:, 1] - block[:, 0], block[:, 2] - block[:, 0]))
        nn *= np.sign((nn * block[:, 0]).sum(1))[:, None]
        direct = (nn * block[:, 0]).sum(1) / ((nn @ (0.3 * v).T).max(1) + 0.35)
        scale = max(scale, 1 / np.maximum(direct, (span / required).max(1)).min())
    return Surface(t * scale), float(scale)


def dent(n):
    t = fan(vertices("cube"))
    # Reentrant pit in +z wall. All chords remain outside the central ball.
    t[(t[:, :, 2] > 0.49).all(1), 0, 2] = 0.34
    return Surface(refine(t, n))


def channel(sites, n, width=0.0, stagger=False):
    """Unit cubic voids, .20 thick partitions, square bores along adjacent axes.
    A single closed manifold bounds the vacuum, without three-way sheet joins.
    """
    sites = set(map(tuple, sites))
    if n < 4 or n % 2 or width not in (0.0, 0.2, 0.4, 0.6):
        raise ValueError("Invalid channel")
    m = max(2, 2 * round(n * width / 2))
    if m >= n and width:
        raise ValueError("Bore too large")
    pieces = []
    for s in sorted(sites):
        for d in range(3):
            u, v, w = np.roll(np.eye(3), -d, axis=0)
            for sign in (-1, 1):
                neighbor = tuple(np.array(s) + sign * u)
                hole = bool(width and neighbor in sites)
                shift = (
                    0.10 * (-1) ** int(min(s[d], neighbor[d]))
                    if stagger and hole
                    else 0
                )

                def axis(delta, hole=hole):
                    if not hole:
                        return np.linspace(-0.5, 0.5, n + 1)
                    a, b = delta - width / 2, delta + width / 2
                    side = (n - m) // 2
                    return np.r_[
                        np.linspace(-0.5, a, side + 1)[:-1],
                        np.linspace(a, b, m + 1)[:-1],
                        np.linspace(b, 0.5, side + 1),
                    ]

                x, y = axis(shift), axis(0)
                c = 1.2 * np.array(s) + 0.5 * sign * u
                line = np.linspace(-0.5, 0.5, n + 1)
                alpha = np.minimum(
                    1.0,
                    np.minimum(np.arange(n + 1), np.arange(n, -1, -1))
                    / max(1, (n - m) // 2),
                )
                X = line[:, None] + (x - line)[:, None] * alpha[None, :]
                Y = line[None, :] + (y - line)[None, :] * alpha[:, None]
                p = c + X[..., None] * v + Y[..., None] * w
                keep = np.ones((n, n), bool)
                if hole:
                    lo = (n - m) // 2
                    hi = lo + m
                    keep[lo:hi, lo:hi] = False
                    if sign == 1:
                        for rim in (
                            p[lo : hi + 1, lo],
                            p[lo : hi + 1, hi],
                            p[lo, lo : hi + 1],
                            p[hi, lo : hi + 1],
                        ):
                            grid = (
                                rim[None]
                                + np.linspace(0, 0.2, max(2, round(0.2 * n) + 1))[
                                    :, None, None
                                ]
                                * u
                            )
                            pieces.append(_quads(grid))
                pieces.append(_quads(p, keep))
    return Surface(np.vstack(pieces).round(11) + 0.0)


def _quads(p, keep=None):
    a, b, c, d = p[:-1, :-1], p[1:, :-1], p[1:, 1:], p[:-1, 1:]
    if keep is not None:
        a, b, c, d = [x[keep] for x in (a, b, c, d)]
    return np.stack([a, b, c, a, c, d], axis=-2).reshape(-1, 3, 3)
