"""Independent four-wave solutions and high-order radial sign maps."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from check_voids import direct
from device_search import BASE, GOALS, TEMPS
from laminates import table
from scipy.constants import c, hbar

from casimir_search.em.chamber import (
    NAMES,
    at,
    coefficients,
    integrals,
    project,
    roots,
    weights,
)


def finalists(path):
    with open(path / "polished.csv") as f:
        rows = list(csv.DictReader(f))
    for T in TEMPS:
        for goal in GOALS:
            row = max(
                (r for r in rows if int(r["T"]) == T and r["goal"] == goal),
                key=lambda r: float(r[goal]),
            )
            yield (goal, float(row["nm"]), float(row["t"]), float(row["target"]), T)


def check(job):
    tag, nm, t, d, T = job
    stop = min(0.68, 1 - 60 / nm)
    out = []
    zero = []
    profiles = []
    for q, (m, cut) in enumerate([(30, 70), (48, 98)]):
        w, bath = weights(nm, t, T, m, cut)
        s = coefficients(w, bath)
        cap = weights(nm, t, T, m, cut, cap=True)[0]
        for j, name in enumerate(NAMES):
            points = roots(s[j], stop)
            zero.append(
                {
                    "tag": tag,
                    "nm": nm,
                    "t": t,
                    "T": T,
                    "q": q,
                    "field": name,
                    "count": len(points),
                    "radius_nm": (points[0] * nm / 2 if points else ""),
                    "center": s[j, 0],
                    "at_target": at(s[j], d / nm),
                    "end": at(s[j], stop),
                    "end_nm": nm * stop / 2,
                }
            )
        if q:
            for x in np.unique(np.r_[np.linspace(0, stop, 171), d / nm]):
                profiles.append(
                    dict(
                        tag=tag,
                        nm=nm,
                        t=t,
                        T=T,
                        radius_nm=nm * x / 2,
                        **dict(zip(NAMES, at(s, x), strict=True)),
                    )
                )
        # Separate cap shifts for the SIGNED core mean only.
        values = integrals(s, d / nm, 56)
        core = project(nm, t, 50, values)
        mean = values["signed"] / (d / nm) ** 3
        shift = 3 * at((cap - w)[:2] / np.arange(1, m + 1), d / nm)
        if q:
            alt = (
                direct(nm, t, "Al", np.array([d / (2 * nm)]), T, 27, 82)[0]
                * hbar
                * c
                / (nm * 1e-9) ** 4
            )
            np.testing.assert_allclose(alt, mean, rtol=5e-8, atol=2e-10)
        out.append(
            dict(
                tag=tag,
                nm=nm,
                t=t,
                T=T,
                target=d,
                q=q,
                mean=mean,
                direct=alt if q else "",
                low=mean + shift[0],
                high=mean + shift[1],
                bath=bath,
                **core,
                **{
                    "all_" + k: v
                    for k, v in project(
                        nm, t, 50, integrals(s, stop, 32 + 64 * q)
                    ).items()
                },
            )
        )
    return out, zero, profiles


if __name__ == "__main__":
    root = Path(sys.argv[1])
    jobs = [("reference", *row, 300) for row in BASE]
    if len(sys.argv) > 2:
        jobs.extend(finalists(Path(sys.argv[2])))
    with ProcessPoolExecutor(6) as pool:
        data = list(pool.map(check, jobs))
    for i, name in enumerate(["verified", "zeros", "profiles"]):
        table(root, name, (r for result in data for r in result[i]))
