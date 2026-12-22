"""Direct surface trace control for Voronoi cells with very short edges."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from laminates import table

from casimir_search.em.accessible import stress_scores
from casimir_search.em.cells import planes, unit, vertices
from casimir_search.em.sources import interior
from casimir_search.em.targets import sample


def evaluate(job):
    name, n, angle = job
    v = vertices(name)
    eq = planes(v)
    i = np.arange(n) + 0.5
    az = angle + np.pi * (3 - np.sqrt(5)) * i
    z = 1 - 2 * i / n
    r = np.sqrt(1 - z * z)
    u = np.stack([r * np.cos(az), r * np.sin(az), z], axis=1)
    span = (u @ eq[:, :3].T) / (-eq[:, 3])
    xyz = u / span.max(1, keepdims=True)
    idx = span.argmax(1)
    absent = np.setdiff1d(np.arange(len(eq)), idx)
    # Force an interior witness on each previously missed facet.
    for j in absent:
        face = v[np.abs(v @ eq[j, :3] + eq[j, 3]) < 1.0e-8]
        xyz = np.vstack([xyz, face.mean(0)])
    normals = eq[np.r_[idx, absent], :3]
    b = unit(np.cross(normals, np.eye(3)[np.argmin(abs(normals), axis=1)]))
    tangent = np.stack([b, np.cross(normals, b)], axis=1)
    depth = 0.32 if n < 550 else 0.25
    bc = xyz, tangent, xyz * (1 + depth)
    p, w = sample(
        SimpleNamespace(target="ball", side=(4 * np.pi / 3) ** (1 / 3) * 0.15),
        3 if n < 550 else 4,
    )
    f = interior(
        None,
        p[:-4],
        None,
        22 if n < 550 else 28,
        36 if n < 550 else 44,
        dual=True,
        boundary=bc,
    )
    stats = stress_scores(f.tensor, w[:-4])
    return {
        "name": name,
        "n": n,
        "angle": angle,
        "depth": depth,
        "faces": len(eq),
        "hit": len(np.unique(np.r_[idx, absent])),
        "extra": len(absent),
        "mean": stats["mean"],
        "peak": stats["peak"],
        "least": stats["mean"] + stats["pressure0"],
    }


if __name__ == "__main__":
    root = Path(sys.argv[1])
    jobs = product(
        [f"disorder{i}" for i in range(1, 4)],
        (320, 680),
        (0.0, 0.71),
    )
    with ProcessPoolExecutor(8) as pool:
        table(root, "irregular", pool.map(evaluate, jobs))
