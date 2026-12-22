"""Deterministic temperature-specific screening and independent objective refinement."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from laminates import table
from scipy.optimize import minimize

from casimir_search.em.chamber import field, integrals, project, roots

BASE = [(500, 50, 225), (510, 36, 225), (366, 35, 140.8)]
TEMPS = (4, 20, 77, 150, 225, 300)
GOALS = ("energy", "nec", "specific")
SETTINGS = ((15, 40), (30, 70), (48, 98))


def score(job):
    nm, t, T = job[:3]
    q = job[3] if len(job) > 3 else 0
    s = field(nm, t, T, *SETTINGS[q])
    stop = min(0.68, 1 - 60 / nm)
    values = integrals(s, stop, 24 if q == 0 else 56)
    edges = [roots(s[i], stop) for i in [2, 5, 6]]
    return dict(
        nm=nm,
        t=t,
        T=T,
        q=q,
        stop=stop,
        **{
            name: nm * (rr[0] if rr else (stop if s[i, 0] < 0 else 0))
            for i, name, rr in zip(
                [2, 5, 6], ["target", "radial", "tangential"], edges, strict=True
            )
        },
        **project(nm, t, 50, values),
    )


def polish(job):
    nm, t, T, key = job

    def objective(x):
        return -score((x[0], x[1], T))[key]

    res = minimize(
        objective,
        [nm, t],
        method="Nelder-Mead",
        bounds=[(100, 3000), (10, 120)],
        options={"xatol": 0.03, "fatol": 1e-8, "maxiter": 120},
    )
    return dict(
        goal=key,
        seed_nm=nm,
        seed_t=t,
        n=res.nfev,
        success=res.success,
        **score((*res.x, T, 1)),
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ProcessPoolExecutor(12) as pool:
        mesh = product(
            [
                100,
                130,
                165,
                200,
                230,
                260,
                290,
                320,
                350,
                366,
                380,
                400,
                430,
                460,
                500,
                510,
                550,
                600,
                700,
                850,
                1000,
                1300,
                1650,
                2000,
                2500,
                3000,
            ],
            [10, 14, 18, 22, 26, 30, 32, 34, 35, 36, 38, 40, 45, 50, 60, 80, 120],
            reversed(TEMPS),
        )
        rows = list(pool.map(score, mesh))
        table(root, "grid", rows)
        jobs = []
        for T, key in product(TEMPS, GOALS):
            out = []
            for row in sorted([r for r in rows if r["T"] == T], key=lambda r: -r[key]):
                x = np.array([row["nm"], row["t"]])
                if all(np.linalg.norm((x - y) / [60, 9]) > 1 for y in out):
                    out.append(x)
                if len(out) == 2:
                    break
            jobs.extend((*x, T, key) for x in out)
        table(root, "polished", pool.map(polish, jobs))
