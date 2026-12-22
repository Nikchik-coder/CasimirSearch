"""Finite open guide screens and centered axial controls."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from casimir_search.em.bore import experiment
from casimir_search.em.passage import SI, L, Section, solve
from casimir_search.em.radial_medium import medium


def trials(mode):
    if mode == "scan":
        for q in (0, 1, 2):
            for d in (80, 100, 120, 150, 180, 210, 240, 270, 300, 335):
                yield "sphere", d, q
            yield from product(
                ["tube", "plate", "rings", "torus", "wave", "skew"],
                [100, 160, 210],
                [q],
            )
    if mode == "chains":
        for q in (0, 1):
            for n in (1, 2, 4, 8, 16, 32, 64):
                for name, d in [
                    ("sphere", 120),
                    ("sphere", 210),
                    ("tube", 120),
                    ("wave", 120),
                ]:
                    yield name, d, q, n


def run(item):
    dest, i, args = item
    row, data = experiment(*args)
    np.save(dest / f"{i}.npy", data)
    return dict(id=i, **row)


def controls():
    print(
        "Bulk sphere axial NEC at center",
        4 / 3 * medium(0, 1.675, [0.001], L, "Al", 6, 80, 40)[0, 0, 0] * SI,
    )
    for n in (18, 32):
        r = np.linspace(0, 800, n + 1)
        p = ([200, 100, 100, 200], [0, 800, 800, 0], [800] * 4)
        print(
            "plate",
            n,
            solve(Section(r, 1), p, 20, 10, metal="PEC")[0][2, 0, 0],
            "exact",
            -(np.pi**2) * SI / (180 * 16),
        )


def campaign(dest, jobs):
    with ProcessPoolExecutor(10) as pool, (dest / "scan.csv").open("w") as out:
        for i, row in enumerate(
            pool.map(run, ((dest, i, args) for i, args in enumerate(jobs)))
        ):
            if not i:
                writer = csv.DictWriter(out, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(i, row["name"], row["N"], row["local"], row["complete"])


if __name__ == "__main__":
    if sys.argv[2] == "scan":
        controls()
    campaign(Path(sys.argv[1]), trials(sys.argv[2]))
