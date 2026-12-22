"""Search interior phase advance in the trusted weak periodic family."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from light_rays import write
from scipy.optimize import brentq, minimize_scalar

from casimir_search.em.guide_modes import SI, D, modes, periodic
from casimir_search.em.optics import phase_time


def trial(item):
    scale, eps, q = item
    row = periodic(scale, eps, q)
    return dict(
        **row,
        advance_s=phase_time(row["negative"]),
        net_s=phase_time(row["mean"] * scale * D),
    )


def search(eps):
    history = []

    def f(x):
        r = trial((x, eps, 1))
        history.append(r)
        return -r["negative"]

    minimize_scalar(f, method="bounded", bounds=(2, 6), options={"xatol": 0.0005})
    return history


def audit(job):
    scale, eps, m, n, cut = job
    Q = 2 * np.pi / ((1 - eps) * scale)
    a = modes(Q, eps, m, n, cut)
    coeff = np.bincount(abs(np.arange(-m, m + 1)), a) * SI * (100 * (1 - eps) / D) ** 4
    j = np.arange(1, m + 1)

    def value(t):
        return coeff[0] + coeff[1:] @ np.cos(j * 2 * np.pi * t)

    t = brentq(value, 0, 0.5)
    neg = (
        -2
        * scale
        * D
        * (t * coeff[0] + coeff[1:] @ (np.sin(2 * np.pi * t * j) / (2 * np.pi * j)))
    )
    return dict(
        scale=scale,
        eps=eps,
        m=m,
        n=n,
        cutoff=cut,
        center=value(0),
        width_nm=2 * t * D * scale,
        negative=neg,
        advance_s=phase_time(neg),
        net_s=phase_time(coeff[0] * scale * D),
        **{f"h{i}": coeff[i] if i <= m else 0 for i in range(12)},
    )


def run(root):
    amplitudes = (0.002, 0.01, 0.02, 0.04, 0.06, 0.07, 0.075, 0.08)
    jobs = list(product(np.arange(2, 8.01, 0.25), amplitudes, (0,)))
    with ProcessPoolExecutor(8) as pool:
        grid = list(pool.map(trial, jobs))
        write(root, "pitch_grid", grid)
        fine = list(pool.map(search, amplitudes))
        write(root, "pitch_steps", [row for series in fine for row in series])
        winners = [max(r, key=lambda row: row["negative"]) for r in fine]
        audit_jobs = [
            (w["scale"], w["eps"], *config)
            for w in winners
            for config in [(7, 54, 28), (9, 66, 33), (11, 80, 36)]
        ]
        rows = list(pool.map(audit, audit_jobs))
        write(root, "pitch_check", rows)
        for w in rows[2::3]:
            print(w["eps"], w["scale"], w["negative"], w["advance_s"], w["net_s"])


if __name__ == "__main__":
    run(Path(sys.argv[1]))
