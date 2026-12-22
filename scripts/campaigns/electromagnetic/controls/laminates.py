"""Spatially resolved stack controls, dimensionless in hbar*c/gap^4."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from casimir_search.em.stacks import finite_stack, gap_stress

SIZES = (10, 50, 100, 500, 1000, 5000, 10000, 100000)
TEMP = (0, 4, 20, 77, 300)
METALS = ("Au", "Ag", "Al")


def grid(task):
    nm, t, m, T, q = task
    settings = {"order": (52, 94)[q], "cut": (34, 50)[q], "bins": (12, 24)[q]}
    data, field = gap_stress(nm * 1.0e-9, t * 1.0e-9, m, T, **settings)
    single = gap_stress(nm * 1.0e-9, t * 1.0e-9, m, T, left=1, right=1, **settings)[0]
    row = dict(
        nm=nm,
        t=t,
        model=m,
        T=T,
        q=q,
        **data,
        single=single["mean"],
        single_negative=single["negative"],
        single_null=single["null_z"],
        delta=data["mean"] - single["mean"],
        delta_null=data["null_z"] - single["null_z"],
    )
    return row, field


def run(task):
    nm, t, m, count, q = task
    rows = []
    for i, (r, f) in enumerate(
        finite_stack(
            count,
            nm * 1.0e-9,
            t * 1.0e-9,
            m,
            order=(66, 112)[q],
            cut=(38, 54)[q],
            bins=32,
        )
    ):
        rows.append(dict(nm=nm, t=t, model=m, n=count, q=q, i=i, **r))
    return rows


def table(root, name, rows):
    with (root / (name + ".csv")).open("x") as out:
        for i, r in enumerate(rows):
            if i == 0:
                writer = csv.DictWriter(out, fieldnames=r, lineterminator="\n")
                writer.writeheader()
            writer.writerow(r)
        print(name, i + 1, flush=True)


def benchmark():
    # Per conductive plane, not per gap. Homogeneity gives E=sum(p*d)/3.
    for eta in [1.0e-3, 1.0e-5, 1.0e-7]:
        for n in (2, 3, 4, 5, 6, 0):
            kwargs = {"order": 260, "cut": 36, "bins": 1, "eta": eta}
            if n:
                p = (
                    sum(
                        d["load"]
                        for d, _ in finite_stack(n - 1, 1.0e-6, 0, "sheet", **kwargs)
                    )
                    / n
                )
            else:
                p = gap_stress(1.0e-6, 0, "sheet", **kwargs)[0]["load"]
            b = p / (-(np.pi**2) / 240) / (eta / (2 * np.pi))
            yield {
                "eta": eta,
                "planes": n,
                "b": b,
                "table": {
                    2: 1.48641,
                    3: 2.02535,
                    4: 2.30086,
                    5: 2.46766,
                    6: 2.57937,
                    0: np.pi,
                }[n],
            }


if __name__ == "__main__":
    root = Path(sys.argv[1])
    table(root, "stack_check", benchmark())
    with ProcessPoolExecutor(7) as workers:
        tasks = product(
            [
                (500, 50, "Au"),
                (1000, 50, "Al"),
                (5000, 50, "Ag"),
                (1000, 0, "sheet"),
                (1000, 0, "PEC"),
            ],
            (1, 2, 3, 4, 8, 16, 32),
            range(2),
        )
        table(
            root,
            "finite",
            (
                r
                for rows in workers.map(run, [(*a, n, q) for a, n, q in tasks])
                for r in rows
            ),
        )
        jobs = list(product(SIZES, (0,), ("PEC",), TEMP, range(2))) + list(
            product(SIZES[3:], (50, 100, 200), METALS, TEMP, range(2))
        )
        results = list(workers.map(grid, jobs))
        table(root, "periodic", [r for r, f in results])
        np.savez_compressed(
            root / "profiles.npz", u=np.array([f for r, f in results if r["q"]])
        )
