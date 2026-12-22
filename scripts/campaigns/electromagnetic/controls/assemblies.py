"""A, B and C finite devices and asymptotic material usage. No field solves here."""

import csv
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np
from laminates import table
from scipy.constants import c, hbar
from scipy.spatial import ConvexHull

from casimir_search.em.cells import FOAMS, motif, planes
from casimir_search.em.devices import frontier, project
from casimir_search.em.interiors import cube_tensor, unit_rule

DIMS = (
    (1, 1, 1),
    (2, 1, 1),
    (2, 2, 1),
    (2, 2, 2),
    *((n, n, n) for n in (3, 4, 5, 10, 100, 1000)),
)
SIDES = (0.001, 0.01, 0.1, 1.0)


def walls(name):
    """Match complete polygon centroids across a lattice, then count translated pairs."""
    b, cells = motif(name)
    volume = abs(np.linalg.det(b))
    faces = []
    for s, v in cells:
        for e in planes(v):
            q = v[np.abs(v @ e[:3] + e[3]) < 1e-8]
            p = q - q.mean(0)
            a = p[np.argmax(np.linalg.norm(p, axis=1))]
            a = a / np.linalg.norm(a)
            area = ConvexHull(p @ np.stack([a, np.cross(e[:3], a)]).T).volume
            faces.append((q.mean(0) + s, area, q + s))
    links = []
    lookup = {}
    for i, (p, A, v) in enumerate(faces):
        for d in product(range(-1, 2), repeat=3):
            lookup.setdefault(tuple((p + d @ b).round(7)), []).append((i, d))
    for j, (p, A, v) in enumerate(faces):
        [(i, d)] = [(i, d) for i, d in lookup[tuple(p.round(7))] if i != j or any(d)]
        _, second, u = faces[i]
        np.testing.assert_allclose(second, A, atol=1.0e-9)
        np.testing.assert_allclose(
            np.min(np.linalg.norm(v[:, None] - u - d @ b, axis=2), axis=1), 0, atol=1e-8
        )
        links.append((A, np.abs(d)))
    area = sum(a for a, d in links)
    for dims in DIMS:
        units = math.prod(dims)
        full = units * area
        shared = sum(a * math.prod(np.maximum(0, dims - d)) for a, d in links) / 2
        N = len(cells) * units
        yield {
            "name": name,
            "shape": "x".join(map(str, dims)),
            "N": N,
            "volume": volume * units,
            "area": full - shared,
            "area_each": (full - shared) / N,
            "saving": shared / full,
            "bulk_per_unit_volume_cell": 0.5
            * area
            / len(cells)
            / (volume / len(cells)) ** (2 / 3),
        }


def scaling(root):
    for q in range(2):
        x, w = unit_rule((6, 11)[q])
        f = cube_tensor(0.15 * x, 1.0, order=(64, 110)[q])
        wt = np.prod(np.meshgrid(w, w, w), axis=0).ravel() * 0.027
        rho = f[:, 0, 0]
        if q:
            X = np.linspace(-0.15, 0.15, 19)
            np.savez_compressed(root / "cube_map.npz", axis=X, t=cube_tensor(X, 1.0))
        for dims in DIMS:
            n = math.prod(dims)
            for test, D in [("A", 1.0e-6), ("B", 1.0e-3 / n ** (1 / 3))]:
                # In B, 2 and 4 cells change the outer aspect. Compare at fixed volume only.
                unit = n * hbar * c / D
                area = 3 * n + sum(n // d for d in dims)
                yield {
                    "q": q,
                    "test": test,
                    "shape": "x".join(map(str, dims)),
                    "N": n,
                    "side_m": D,
                    "outer_m3": n * D**3,
                    "shared_m2": area * D**2,
                    "unshared_m2": 6 * n * D**2,
                    "negative_J": unit * (wt @ np.maximum(0, -rho)),
                    "signed_J": unit * (wt @ rho),
                    "null_J": unit * (wt @ (rho + f[:, 3, 3])),
                    "mean": wt @ rho / 0.027,
                }


def records(p):
    for row in csv.DictReader(p.open()):
        if row["q"] == "1" and row["model"] != "PEC":
            yield {k: v if k == "model" else float(v) for k, v in row.items()}


def devices(parent, side):
    for row in records(parent / "voids-01" / "voids.csv"):
        for lattice in ("sc", "bcc", "fcc"):
            for seam in (50, 200):
                yield project(row, lattice, side, seam)
    for row in records(parent / "laminates-01" / "periodic.csv"):
        yield project(row, "film", side)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    table(root, "sharing", (r for name in FOAMS[:-2] for r in walls(name)))
    table(root, "scaling", scaling(root))
    rows = list(devices(root.parent, 0.01))
    table(root, "search", rows)
    table(root, "pareto", frontier(rows))
    table(
        root,
        "devices",
        (
            max(
                (
                    r
                    for r in devices(root.parent, side)
                    if r["T"] == T and (r["lattice"] == "film") == flat
                ),
                key=lambda r: (r["negative_J"], -r["signed_J"]),
            )
            for side, T, flat in product(SIDES, (0, 4, 300), (False, True))
        ),
    )
