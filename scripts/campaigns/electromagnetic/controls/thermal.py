"""Material-sensitive radius search and finite temperature stress checks."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from clearance import V
from scipy.constants import Boltzmann, c, hbar
from transition import C, D

from casimir_search.em.films import stress
from casimir_search.em.radial_medium import medium


def layer(job):
    nm, model, T, a, q = job
    length = nm * 1e-9
    bath = np.pi**2 / 15 * (Boltzmann * T * length / (hbar * c)) ** 4
    arr = medium(
        a,
        D + 0.2,
        [C, D],
        length,
        model,
        (68, 108)[q],
        (88, 144)[q],
        (76, 110)[q],
        temperature=T,
    )
    energy = 4 * np.pi / V * (D**3 * arr[1, 1, -1] - C**3 * arr[1, 1, 0])
    return {
        "nm": nm,
        "model": model,
        "T": T,
        "a": a,
        "q": q,
        "induced": energy,
        "bath": bath,
        "total": energy + bath,
        "total_J_m3": (energy + bath) * hbar * c / length**4,
        "signed_J": (energy + bath) * hbar * c * V / length,
    }


def planar(job):
    nm, model, a = job
    length = nm * 1e-9
    u, p, _ = medium(
        a, a + 1, [a + 0.5], length, model, 36 * (a + 1), 136, 42, temperature=300
    )[1, :, 0]
    ref = stress(length, model, 300, order=144)
    return {
        "nm": nm,
        "model": model,
        "radius": a,
        "U": u,
        "plane": ref["center"],
        "p": p,
        "p_plane": ref["net_load"],
    }


def plan():
    for nm in (1000, 2500, 5000, 10000, 20000, 50000, 100000):
        for model in ("PEC", "Au", "Ag", "Al"):
            for temp in [0, 4, 300] if nm >= 5000 and model == "Au" else [0, 300]:
                for a in sorted(set([0.4902280898] + [i / 40 for i in range(23)])):
                    for q in range(2):
                        yield nm, model, temp, a, q


if __name__ == "__main__":
    with ProcessPoolExecutor(8) as pool:
        for name, fn, tasks in [
            ("warm_limit", planar, product([1000, 10000], ["PEC", "Au"], [8, 32, 64])),
            ("thermal", layer, plan()),
        ]:
            with (Path(sys.argv[1]) / (name + ".csv")).open("x") as stream:
                for i, row in enumerate(pool.map(fn, tasks)):
                    if i == 0:
                        writer = csv.DictWriter(
                            stream, fieldnames=row, lineterminator="\n"
                        )
                        writer.writeheader()
                    writer.writerow(row)
                    if i % 100 == 0:
                        print(name, i, flush=True)
