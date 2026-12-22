"""Larger accessible disks using the independent integral equation."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from casimir_search.em.ring_current import contour
from casimir_search.em.ring_tensor import term


def job(t):
    root, hole, q = t
    rz = np.column_stack([np.linspace(0, hole / 2 - 1, 17), np.zeros(17)])
    h, n, a, d, M = [(22, 16, 30, 2, 7), (14, 22, 44, 2, 10), (10, 22, 44, 2, 12)][q]
    pts = contour("sphere", hole, h)
    fields = np.array([term(pts, rz, m, n, 14, a, d, 36) for m in range(M + 1)])
    arr = np.column_stack([rz, fields.sum(0), fields[-1]])
    np.save(root / f"{hole}.{q}.npy", arr)
    return hole, q, arr[:, [2, 3, 6, 7]].sum(1).min(), abs(fields[-1]).max()


if __name__ == "__main__":
    with ProcessPoolExecutor(9) as pool:
        for row in pool.map(
            job,
            product(
                [Path(sys.argv[1])],
                [80, 100, 120, 140, 160, 180, 200, 210, 220],
                range(2),
            ),
        ):
            print(*row)
