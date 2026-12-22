"""Direct decaying Bessel waves in the host, plus periodic local refinement."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from check_voids import waves
from device_web import account, screen
from laminates import table
from scipy.constants import c, hbar, k

from casimir_search.em.films import dispersion
from casimir_search.em.interiors import unit_rule
from casimir_search.em.shared import web_shift


def direct(D, d):
    L = D * 1e-9
    theta = k * 300 * L / (hbar * c)
    step = 2 * np.pi * theta
    z = np.arange(step, 84, step)
    km = np.sqrt(z * z + dispersion(z, L, "Al")[0])
    x, w = unit_rule(24)
    r = np.r_[x, 1.0] * d / (2 * D)
    v = z[:, None] * r
    energy = np.zeros(len(r))
    for l in range(1, 27):
        I, K, b, g = waves(l, z * 0.5)
        G = waves(l, km * 0.5)[3]
        te = (g - G) / (b + G)
        y = (z / km) ** 2
        tm = (g - y * G) / (b + y * G)
        a, e, H, J = waves(l, v)
        beta = a / e * (K / I)[:, None] * np.exp(-2 * z[:, None] * (0.5 - r))
        f = beta * (H**2 + l * (l + 1) - v * v) / (H + J)
        zero = l * (2 * r) ** (2 * l + 1)
        energy += (
            step * (2 * l + 1) * ((te + tm) @ f + zero / 2) / (8 * np.pi**2 * r**3)
        )
    energy = (energy + np.pi**2 / 15 * theta**4) * hbar * c / L**4
    return (3 * w * x * x) @ energy[:-1], energy[-1]


def verify(job):
    D, web, rank = job
    base = screen((D, web))
    d = base["target"]
    ref, edge = direct(D, d)
    np.testing.assert_allclose(ref, base["mean"], atol=2e-10)
    np.testing.assert_allclose(edge, 0, atol=2e-9)
    L, q, dist, n, cut = [
        (7, 3, 1.5, 23, 26),
        (10, 4, 1.5, 28, 30),
        (10, 4, 1.5, 999, 23),
    ][rank]
    info = web_shift(D, d, web, L, q, dist, n, cut)
    row = dict(
        nm=D,
        web=web,
        target=d,
        q=rank,
        L=L,
        mean=ref,
        edge=edge,
        residual=ref - base["mean"],
        unpaired=base["signed"],
        **info,
        **account(D, web, d, ref + info["shift"]),
    )
    print(D, web, rank, row["signed"], flush=True)
    return row


if __name__ == "__main__":
    jobs = [(D, w, 0) for D, w in product(range(320, 356, 5), (34, 50))]
    jobs.extend(
        (D, w, 1) for D, w in [(330, 34), (340, 34), (335, 50), (340, 50), (345, 50)]
    )
    jobs.append((335, 34, 2))
    with ProcessPoolExecutor(8) as pool:
        table(Path(sys.argv[1]), "web_check", pool.map(verify, jobs))
