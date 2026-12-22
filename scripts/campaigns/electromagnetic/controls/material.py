"""Parallel half-spaces and films. Physical dimensions are input in nm."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

from scipy.constants import c, hbar

from casimir_search.em.films import stress


def evaluate(task):
    nm, model, temp, film, beta, q = task
    gap = nm * 1e-9
    result = stress(
        gap, model, temp, film * 1e-9, beta=beta, order=(64, 112)[q], cut=(48, 68)[q]
    )
    factor = hbar * c / gap**4
    return dict(
        nm=nm,
        model=model,
        temperature=temp,
        film_nm=film,
        beta=beta,
        q=q,
        **result,
        J_m3=result["mean"] * factor,
        total_J_m3=result["total_mean"] * factor,
        net_Pa=result["net_load"] * factor,
        load_uN_per_mm2=result["net_load"] * factor,
    )


if __name__ == "__main__":
    tasks = [
        (nm, model, t, film, beta, q)
        for nm, (model, film, beta), t, q in product(
            (
                10,
                20,
                50,
                100,
                200,
                500,
                1000,
                1500,
                2000,
                3000,
                5000,
                10000,
                30000,
                100000,
            ),
            [(m, 0, 0) for m in ["PEC", "plasma", "Drude", "Au", "Ag", "Al"]]
            + [(m, 50, 0) for m in ["Au", "Ag", "Al"]]
            + [("Drude", 0, 1.08e6)],
            (0, 300),
            (0, 1),
        )
    ]
    with (
        ProcessPoolExecutor(6) as pool,
        (Path(sys.argv[1]) / "plates.csv").open("x") as out,
    ):
        for i, row in enumerate(pool.map(evaluate, tasks)):
            if not i:
                writer = csv.DictWriter(out, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            if i % 50 == 0:
                print(i, len(tasks))
