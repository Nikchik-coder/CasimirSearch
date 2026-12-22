"""Paired sensitivity to a 2 nm internal liner, 300 K, homothetic shapes."""

import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from itertools import product
from pathlib import Path

import numpy as np
from laminates import table

from casimir_search.em.aluminum import evaporated, sapphire
from casimir_search.em.cell_modes import means, spectrum
from casimir_search.em.chamber import at, field
from casimir_search.em.device_geometry import free, support
from casimir_search.em.oxide_cell import Oxide


def run(job):
    D, t, kind, ox, deform, q = job
    a, b = (0.09, 0.0525) if deform else (0.0, 0.0)
    f = partial(free, a=a, b=b, c=0.0)
    L, n, N, cut = [(8, 18, 22, 44), (11, 24, 28, 50)][q]
    mat = evaporated(t, 56) if kind == "evap" else None
    basis = Oxide(f, L, n, D, ox) if ox else None
    result = spectrum(f, D, t, L, n, N, cut, basis=basis, material=mat)
    pitch = (D + 2 * (t + ox)) * support(a, b) + 50
    size = np.arange(100, 181)
    mu = means(D, size / 2, result)
    scores = 1e3 * mu * np.sqrt(2) * np.pi / 6 * (size / pitch) ** 3
    i = scores.argmin()
    exact = ""
    if not deform:
        s = field(D, t, 300, 42, 90, material=mat or "Al", oxide=ox, surface=sapphire)
        exact = 3 * at(s[3], size[i] / D)
    ans = {
        "nm": D,
        "t": t,
        "kind": kind,
        "oxide": ox,
        "a": a,
        "b": b,
        "q": q,
        "pitch": pitch,
        "target": size[i],
        "mean": mu[i],
        "direct": exact,
        "signed": scores[i],
        "at140": scores[40],
    }
    print(job, scores[i], flush=True)
    return ans


if __name__ == "__main__":
    jobs = [
        (nm, t, kind, ox, deform, q)
        for nm, t, kind, ox in [
            (366, 34, "Al", 2),
            (366, 35, "Al", 2),
            (398, 34, "Al", 2),
            (366, 37.5, "evap", 0),
            (366, 37.5, "evap", 2),
            (400.6, 37.5, "evap", 2),
        ]
        for deform, q in product((False, True), (0, 1))
    ]
    with ProcessPoolExecutor(12) as pool:
        table(Path(sys.argv[1]), "coating", pool.map(run, jobs))
