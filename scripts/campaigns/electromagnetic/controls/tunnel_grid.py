"""Volume solver sweep with fixed transverse dimensions."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from casimir_search.em.tunnels import FAMILIES, SCALES, grid_case


def run(item):
    root, i, p = item
    row, path = grid_case(*p)
    np.save(root / f"{i}.npy", path)
    return dict(id=i, **row)


def campaign(root, trials):
    with ProcessPoolExecutor(12) as pool, (root / "grid.csv").open("x") as f:
        for i, row in enumerate(
            pool.map(run, ((root, i, p) for i, p in enumerate(trials)))
        ):
            if not i:
                writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
            print(
                i, row["name"], row["scale"], row["local"], row["longest"], row["ratio"]
            )


def cases():
    for q in (0, 1):
        for name, scale in product(FAMILIES, SCALES):
            yield name, scale, q
    for name in ("cosine", "straight", "spline"):
        for scale in SCALES:
            yield name, scale, 0, "PEC"


if __name__ == "__main__":
    campaign(Path(sys.argv[1]), cases())
