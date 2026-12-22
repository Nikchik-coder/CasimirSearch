"""Resolve thin above-threshold regions by inverting the last coordinate."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from capacity import LEVELS, candidates

from casimir_search.em.interiors import cube_tensor, unit_rule


def evaluate(task):
    _, size, d, q = task
    n = (120, 280)[q]
    extent = size - d
    t, w = unit_rule(n)
    x = extent * (1 - (1 - t) ** 2)
    wt = 2 * extent * (1 - t) * w
    u = np.r_[0, x, extent]
    P = -cube_tensor(u, 2 * size, 164, separable=True)
    total = np.zeros(len(LEVELS))
    for i in range(1, n + 1):
        # For each (x,y) invert -rho = Pxy + Pxz + Pyz along z.
        g = P[1:-1, :] + P[i, :] + P[i, 1:-1, None]
        for j, k in enumerate(LEVELS):
            if k <= g[0, 0]:
                total[j] += wt[i - 1] * extent**2
                continue
            if k >= g[-1, -1]:
                continue
            lo = np.clip((g < k).sum(1) - 1, 0, len(u) - 2)
            v = np.arange(n)
            a, b = g[v, lo], g[v, lo + 1]
            y = (k - a) / np.maximum(b - a, 1.0e-20)
            z = u[lo] + np.clip(y, 0, 1) * (u[lo + 1] - u[lo])
            z[g[:, -1] <= k] = extent
            z[g[:, 0] >= k] = 0
            total[j] += wt[i - 1] * (wt @ (extent - z))
    return dict(
        size=size, delta=d, q=q, n=n, **{f"V{k}": 8 * t for k, t in zip(LEVELS, total)}
    )


if __name__ == "__main__":
    with (
        ProcessPoolExecutor(6) as pool,
        (Path(sys.argv[1]) / "threshold.csv").open("x") as stream,
    ):
        for i, row in enumerate(
            pool.map(evaluate, [x for x in candidates() if x[0] == "cube"])
        ):
            if not i:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            if i % 10 == 0:
                print(i, flush=True)
