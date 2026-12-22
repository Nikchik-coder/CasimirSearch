"""Length scaling independent of the finite-passage discretizations."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

from casimir_search.em.guide_modes import clamped, periodic
from casimir_search.em.tunnels import SCALES


def solve(job):
    return periodic(*job)


if __name__ == "__main__":
    print("clamped", clamped())
    jobs = product(SCALES, (0.002, 0.02, 0.08), (0, 1, 2))
    with (
        ProcessPoolExecutor(12) as pool,
        (Path(sys.argv[1]) / "period.csv").open("x") as f,
    ):
        for i, r in enumerate(pool.map(solve, jobs)):
            if not i:
                w = csv.DictWriter(f, fieldnames=r, lineterminator="\n")
                w.writeheader()
            w.writerow(r)
            f.flush()
            print(i, r["scale"], r["eps"], r["q"], r["linear"], r["slope"], r["ratio"])
