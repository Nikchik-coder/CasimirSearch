"""Bulk material transfer from planes to the h=.20 spherical layer."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from clearance import V
from scipy.constants import c, hbar
from transition import C, D

from casimir_search.em.films import stress
from casimir_search.em.interiors import unit_rule
from casimir_search.em.radial_medium import medium


def layer(job):
    nm, model, a, q = job
    length = nm * 1e-9
    x, w = unit_rule(6)
    r = C + x * (D - C)
    weights = 4 * np.pi * r * r * w * (D - C) / V
    arr = medium(
        a,
        D + 0.2,
        np.r_[r, C, D],
        length,
        model,
        (72, 110)[q],
        (88, 144)[q],
        (76, 110)[q],
    )
    u, pr, pt = arr[1, :, :-2] @ weights
    endpoint = 4 * np.pi / V * (D**3 * arr[1, 1, -1] - C**3 * arr[1, 1, -2])
    np.testing.assert_allclose(u, endpoint, atol=3e-9, rtol=2e-9)
    return {
        "nm": nm,
        "model": model,
        "a": a,
        "q": q,
        "U": u,
        "pressure_check": endpoint,
        "radial": pr,
        "tangent": pt,
        "Nradial": u + pr,
        "Ntangent": u + pt,
        "J_m3": u * hbar * c / length**4,
        "signed_J": u * hbar * c * V / length,
    }


def planar(job):
    nm, model, a = job
    length = nm * 1e-9
    u, p, _ = medium(a, a + 1, [a + 0.5], length, model, 36 * (a + 1), 136, 42)[1, :, 0]
    ref = stress(length, model, order=144)
    return {
        "nm": nm,
        "model": model,
        "radius": a,
        "U": u,
        "plane": ref["center"],
        "p": p,
        "p_plane": ref["net_load"],
    }


if __name__ == "__main__":
    models = ["PEC", "plasma", "Drude", "Au", "Ag", "Al"]
    layers = product(
        [10, 100, 1000, 2500, 5000, 10000, 20000, 50000, 100000],
        models,
        [0, 0.25, 0.40, 0.45, 0.4902280898, 0.52, 0.55],
        range(2),
    )
    planes = product([100, 10000], ["PEC", "Au", "plasma"], [8, 32, 64])
    with ProcessPoolExecutor(8) as pool:
        for name, fn, tasks in [
            ("planar_limit", planar, planes),
            ("bulk", layer, layers),
        ]:
            with (Path(sys.argv[1]) / (name + ".csv")).open("x") as stream:
                for i, row in enumerate(pool.map(fn, tasks)):
                    if i == 0:
                        writer = csv.DictWriter(
                            stream, fieldnames=row, lineterminator="\n"
                        )
                        writer.writeheader()
                    writer.writerow(row)
                    if i % 50 == 0:
                        print(name, i, flush=True)
