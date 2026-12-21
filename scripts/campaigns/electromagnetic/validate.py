"""Refine finite PEC surfaces against a sphere and the infinite-plate limit."""

import argparse
import csv
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from casimir_search.em.mesh import spherical_shell, square
from casimir_search.em.observables import infinite_plates, null_stress
from casimir_search.em.solver import solve

ROOT = Path(__file__).resolve().parents[3]
# Geometry, mesh, frequency order and upper limit. Gap and shell radius are one.
CASES = [
    *(("shell", i, 20, 16) for i in [0, 1, 2]),
    ("shell", 2, 32, 24),
    *(("squares", i, 20, 24) for i in [4, 6, 8, 12, 16]),
    ("squares", 12, 32, 32),
]
HEADER = [
    "shape",
    "mesh",
    "order",
    "cutoff",
    "faces",
    "edges",
    "T00",
    "Txx",
    "Tyy",
    "Tzz",
    "null_z",
    "interaction_T00",
    "interaction_energy",
    "body0_Fz",
    "reference_T00",
    "relative_difference",
]


def measure(case):
    name, mesh, order, cutoff = case
    if name == "shell":
        scene = [spherical_shell(1, mesh)]
        reference = -0.0381  # Rounded value in Eq. 8.32 of hep-th/0002239.
    else:
        scene = [square(3, z, mesh) for z in (-0.5, 0.5)]
        reference = infinite_plates(1)[0, 0]
    sol = solve(scene, [[0.0, 0.0, 0.0]], order=order, cutoff=cutoff)
    t = sol.tensor[0]
    row = [
        *case,
        sum(len(b.triangles) for b in scene),
        sol.edges,
        *t.diagonal(),
        null_stress(t),
        sol.interaction_tensor[0, 0, 0],
        sol.interaction_energy,
        sol.forces[0, 2],
        reference,
        t[0, 0] / reference - 1,
    ]
    if not np.all(np.isfinite(row[1:])):
        raise ValueError(f"Nonfinite result for {case}")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_id")
    parser.add_argument("--workers", type=int, choices=range(1, 5), default=1)
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.run_id):
        parser.error("Use a fresh simple run ID")
    dest = ROOT / "runs/electromagnetic" / args.run_id
    dest.mkdir(parents=True, exist_ok=False)
    with (
        (dest / "checks.csv").open("x", newline="") as stream,
        ProcessPoolExecutor(args.workers) as pool,
    ):
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(HEADER)
        for row in pool.map(measure, CASES):
            table.writerow(row)
            stream.flush()
            print(
                *row[:4],
                f"T00={row[6]:.9g}, difference from reference={row[-1]:+.2%}",
                flush=True,
            )


if __name__ == "__main__":
    main()
