"""Optimize observation-volume objectives on a size grid with a common target."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from casimir_search.em.accessible import measure, survival
from casimir_search.em.interiors import cube_tensor, spherical, unit_rule

LEVELS = (0, 0.01, 0.1, 1, 10, 100, 1000, 10000)


def candidates():
    for shape in ("cube", "sphere"):
        lo = 0.15 if shape == "cube" else 0.15 * np.sqrt(3)
        upper = np.sqrt(18 / (24 if shape == "cube" else 4 * np.pi))
        for size in np.linspace(lo + 0.10, upper, 13):
            for delta in (0.025, 0.05):
                for quality in range(2):
                    yield shape, size, delta, quality


def evaluate(args):
    shape, size, delta, quality = args
    t = size - delta
    n = (32, 60)[quality]
    x, w = unit_rule(n)
    if shape == "sphere":
        r = t * (1 - (1 - x) ** 2)
        wt = w * 2 * t * (1 - x) * 4 * np.pi * r * r
        density, pr, _pt = spherical(size, np.r_[r, t], quality)[0]
        u = density[:-1]
        peak = density[-1]
        bridge = peak
        area = 4 * np.pi * size**2
        clearance = size - 0.15 * np.sqrt(3)
        avg = 3 * pr[-1]
        # Spherical monotonicity permits continuous inversion at each threshold.
        strength = -density
        if not (np.diff(strength) > 0).all():
            raise ArithmeticError(args)
        radii = PchipInterpolator(strength, np.r_[r, t])(
            np.clip(LEVELS, strength[0], strength[-1])
        )
        occupancy = 4 * np.pi / 3 * (t**3 - radii**3)
        occupancy = np.clip(occupancy, 0, 4 * np.pi / 3 * t**3)
        occupancy[np.asarray(LEVELS) <= strength[0]] = 4 * np.pi / 3 * t**3
    else:
        wt = np.einsum("i,j,k->ijk", w, w, w).ravel() * (2 * t) ** 3
        u = cube_tensor(x * t, size * 2, (88, 136)[quality])[:, 0, 0]
        bridge, peak = cube_tensor(np.array([0, t]), 2 * size)[:, 0, 0][[3, 7]]
        area = 24 * size**2
        clearance = size - 0.15
        avg = None
        occupancy = survival(u, wt, LEVELS)
    if area > 18 + 1e-12 or clearance < 0.1 - 1e-12 or np.max(u) >= 0:
        raise ArithmeticError(args)
    row = measure(u, wt)
    if avg is not None and abs(avg / row["mean"] - 1) > 1.0e-6:
        raise ArithmeticError(args)
    row.update(
        shape=shape,
        size=size,
        area=area,
        h=clearance,
        delta=delta,
        q=quality,
        closed_peak=peak,
        bridge=bridge,
        cv=row["std"] / abs(row["mean"]),
    )
    for z, vol in zip(LEVELS, occupancy, strict=True):
        row[f"V{z}"] = vol
        row[f"components{z}"] = 0 if z >= -peak else (1 if z < -bridge else 8)
    return row


if __name__ == "__main__":
    with (
        ProcessPoolExecutor(8) as pool,
        (Path(sys.argv[1]) / "capacity.csv").open("x") as stream,
    ):
        for i, row in enumerate(pool.map(evaluate, candidates())):
            if i == 0:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            if i % 10 == 0:
                print(i, flush=True)
