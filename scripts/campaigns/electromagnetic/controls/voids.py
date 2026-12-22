"""Neutral spherical void with a finite spherical metal wall in exterior vacuum."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from laminates import METALS, SIZES, TEMP, table
from scipy.constants import c, hbar, k

from casimir_search.em.interiors import unit_rule
from casimir_search.em.radial_medium import medium


def run(job):
    nm, t, m, T, q = job
    x, w = unit_rule((6, 11)[q])
    r = 0.15 * np.r_[x, 1.0]
    wt = 3 * w * x * x
    L = nm * 1e-9
    bath = np.pi**2 / 15 * (k * T * L / (hbar * c)) ** 4
    u, pr, pt = medium(
        0,
        0.5,
        r,
        L,
        m,
        (17, 25)[q],
        (72, 120)[q],
        (34, 52)[q],
        temperature=T,
        film=t * 1e-9 if t else None,
    )[0]
    np.testing.assert_allclose(3 * pr[-1], u[:-1] @ wt, atol=2e-8)
    mean = u[:-1] @ wt + bath
    pr += bath / 3
    pt += bath / 3
    u += bath
    a = u[:-1]
    row = {
        "nm": nm,
        "t": t,
        "model": m,
        "T": T,
        "q": q,
        "boundary": mean - bath,
        "bath": bath,
        "mean": mean,
        "negative": np.maximum(-a, 0) @ wt,
        "positive": np.maximum(a, 0) @ wt,
        "occupied": (a < 0) @ wt,
        "peak_stress": np.max(abs(np.r_[pr, pt])),
        "fixed_null": 4 * mean / 3,
        "radial_null": (a + pr[:-1]) @ wt,
        "tangent_null": (a + pt[:-1]) @ wt,
        "J_m3": mean * hbar * c / L**4,
    }
    return row, np.column_stack([r, u, pr, pt])


if __name__ == "__main__":
    root = Path(sys.argv[1])
    jobs = list(product(SIZES[3:], (50, 100, 200), METALS, TEMP, range(2))) + [
        (1000, 0, "PEC", 0, q) for q in range(2)
    ]
    with ProcessPoolExecutor(6) as pool:
        results = list(pool.map(run, jobs))
    table(root, "voids", [r for r, f in results])
    np.savez_compressed(
        root / "spheres.npz", fields=np.array([f for r, f in results if r["q"]])
    )
