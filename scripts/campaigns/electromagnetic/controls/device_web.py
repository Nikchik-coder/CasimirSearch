"""Direct periodic cavities in a continuous aluminum host. No shell gap."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from laminates import table
from scipy.constants import c, hbar, k
from scipy.optimize import brentq

from casimir_search.em.radial_medium import medium
from casimir_search.em.shared import web_shift


def bulk(D, radii):
    length = D * 1e-9
    bath = np.pi**2 / 15 * (k * 300 * length / (hbar * c)) ** 4
    u, pr, _ = medium(
        0, 0.5, np.atleast_1d(radii) / D, length, "Al", 35, 1, 78, temperature=300
    )[0]
    return (np.array([u, 3 * pr]) + bath) * hbar * c / length**4


def screen(job):
    D, web = job
    u = bulk(D, np.array([0.01, D * 0.34]))[0]
    d = 2 * brentq(lambda r: bulk(D, r)[0, 0], 0.01, D * 0.34) if u[0] < 0 < u[1] else 0
    mean = bulk(D, max(0.01, d / 2))[1, 0]
    return dict(nm=D, web=web, target=d, mean=mean, **account(D, web, d, mean))


def account(D, web, d, mean):
    pitch = D + web
    alpha = np.sqrt(2) * np.pi / 6
    mass = 2700 * (1 - alpha * (D / pitch) ** 3)
    signed = mean * 1e3 * alpha * (d / pitch) ** 3
    return {
        "pitch": pitch,
        "kg_m3": mass,
        "signed": signed,
        "specific": -signed * 1000 / mass,
    }


def periodic(job):
    D, web, d, q = job
    L, n, dist, F, cut = [
        (4, 3, 1.01, 15, 19),
        (6, 3, 1.5, 19, 23),
        (8, 4, 1.5, 24, 27),
        (10, 4, 1.5, 28, 30),
    ][q]
    shift = web_shift(D, d, web, L, n, dist, F, cut)
    mean = bulk(D, d / 2)[1, 0]
    row = dict(
        nm=D,
        web=web,
        target=d,
        q=q,
        L=L,
        bulk=mean,
        unpaired=account(D, web, d, mean)["signed"],
        **shift,
        **account(D, web, d, mean + shift["shift"]),
    )
    print(D, web, q, row["signed"], row["reciprocity"], flush=True)
    return row


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ProcessPoolExecutor(10) as pool:
        grid = list(pool.map(screen, product(range(200, 601, 5), (34, 35, 50, 118))))
        table(root, "web_grid", grid)
        winners = [
            min([r for r in grid if r["web"] == w], key=lambda r: r["signed"])
            for w in (34, 50, 118)
        ]
        cases = [(366, 34, 140), (366, 118, 140)] + [
            (r["nm"], r["web"], r["target"]) for r in winners
        ]
        jobs = [
            (*p, q)
            for q in range(4)
            for p in (cases if q <= 2 else [cases[0], cases[2]])
        ]
        table(root, "web", pool.map(periodic, jobs))
