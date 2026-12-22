"""Engineering sensitivities separated from the baseline search."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from device_search import BASE, GOALS, TEMPS
from laminates import table
from scipy.optimize import minimize_scalar

from casimir_search.em.aluminum import EVAP, evaporated, hard_wall, sapphire
from casimir_search.em.chamber import field, integrals, project, roots


def model(nm, t, T, kind, ox, q):
    film = evaporated(t, (28, 64)[q]) if kind == "evap" else "Al"
    shift = hard_wall if kind == "hydro" else None
    return field(
        nm,
        t,
        T,
        (17, 38)[q],
        (46, 86)[q],
        material=film,
        oxide=ox,
        surface=sapphire,
        longitudinal=shift,
    )


def row(nm, t, T, kind, ox, q, gap=50):
    s = model(nm, t, T, kind, ox, q)
    stop = min(0.68, 1 - 60 / nm)
    v = integrals(s, stop, (24, 64)[q])
    rr = roots(s[2], stop)
    return dict(
        nm=nm,
        t=t,
        T=T,
        kind=kind,
        oxide=ox,
        q=q,
        gap=gap,
        target=nm * (rr[0] if rr else (stop if s[2, 0] < 0 else 0)),
        **project(nm, t, gap, v, oxide=ox),
    )


def tune(job):
    t, T, kind, ox, goal = job

    def objective(d):
        return -row(d, t, T, kind, ox, 0)[goal]

    seed = min(range(150, 1101, 100), key=objective)
    opt = minimize_scalar(
        objective,
        method="bounded",
        bounds=(max(100, seed - 125), seed + 125),
        options={"xatol": 0.1},
    )
    return [dict(goal=goal, **row(opt.x, t, T, kind, ox, q)) for q in (0, 1)]


def vary(job):
    D, w, target, dd, dt, gap = job
    s = model(D + dd, w + dt, 300, "Al", 0, 1)
    core = project(D + dd, w + dt, gap, integrals(s, target / (D + dd), 48))
    return dict(D=D, wall=w, target=target, dd=dd, dt=dt, gap=gap, **core)


def film_check(job):
    D, w, t, kind, ox = job
    return dict(reference=D, nominal=w, **row(D, t, 300, kind, ox, 1))


def rough(job):
    D, t, d, sigma = job
    # Long-correlation local radius ensemble with fixed exterior, fixed mask.
    x, w = np.polynomial.hermite.hermgauss(7)
    values = [vary((D, t, d, 2 * r, -r, 50)) for r in x * np.sqrt(2) * sigma]

    def avg(name):
        return np.dot(w, [v[name] for v in values]) / np.sqrt(np.pi)

    return {
        "nm": D,
        "t": t,
        "target": d,
        "sigma": sigma,
        "energy": avg("energy"),
        "positive": avg("positive"),
        "net": avg("net"),
        "nec": avg("nec"),
        "kg_m3": avg("kg_m3"),
    }


if __name__ == "__main__":
    root = Path(sys.argv[1])
    designs = BASE + [(366.3, 34.33, 140.81), (415.14, 23.41, 163.5)]
    with ProcessPoolExecutor(12) as pool:
        table(
            root,
            "tolerance",
            pool.map(
                vary,
                (
                    (*case, *offset)
                    for case in designs
                    for offset in product((-6, 0, 6), (-3, 0, 3), (40, 50, 60))
                ),
            ),
        )
        table(
            root,
            "roughness",
            pool.map(
                rough, ((*case, sigma) for case in designs for sigma in (0, 1, 2, 4))
            ),
        )
        table(
            root,
            "films",
            pool.map(
                film_check,
                (
                    (D, w, t, kind, ox)
                    for D, w, _ in designs
                    for t, kind in [
                        (w, "Al"),
                        (w, "hydro"),
                        (min(EVAP, key=lambda t, w=w: abs(w - t)), "evap"),
                        (min(EVAP, key=lambda t, w=w: abs(w - t)), "Al"),
                    ]
                    for ox in (0, 1, 2, 4)
                ),
            ),
        )
        jobs = [
            (t, T, kind, ox, k)
            for T, k in product(reversed(TEMPS), GOALS)
            for kind, ox, ts in [
                ("evap", 0, EVAP),
                ("evap", 2, EVAP),
                ("Al", 2, [22, 26, 30, 34, 38, 42, 46]),
                ("hydro", 0, [22, 26, 30, 34, 38, 42, 46]),
            ]
            for t in ts
        ]
        table(root, "thermal_films", (v for pair in pool.map(tune, jobs) for v in pair))
