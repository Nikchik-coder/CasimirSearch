"""Direct four-wave matching and independent volume-pressure check at 300 K."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from laminates import METALS, table
from scipy.constants import c, hbar, k
from scipy.special import ive, kve

from casimir_search.em.films import dispersion
from casimir_search.em.interiors import unit_rule
from casimir_search.em.radial_medium import medium


def waves(l, x):
    i = ive(l + 0.5, x)
    v = kve(l + 0.5, x)
    return (
        np.sqrt(x) * i,
        np.sqrt(x) * v,
        l + 1 + x * ive(l + 1.5, x) / i,
        x * kve(l + 1.5, x) / v - l - 1,
    )


def direct(nm, film, mat, r, temperature=300, modes=34, cut=84):
    L = nm * 1.0e-9
    theta = k * temperature * L / (hbar * c)
    step = 2 * np.pi * theta
    z = np.arange(step, cut, step)
    km = np.sqrt(z * z + dispersion(z, L, mat)[0])
    R = 0.5
    S = 0.5 + film / nm
    p = np.zeros_like(r)
    for l in range(1, modes + 1):
        I, K, b, g = waves(l, z * R)
        hS = waves(l, z * S)[3]
        ir, kr, H, G = waves(l, km * R)
        js, ks, J, F = waves(l, km * S)
        B = np.exp(-km * (S - R)) * ir / js
        C = np.exp(-km * (S - R)) * ks / kr
        A = np.zeros_like(z)
        o = np.ones_like(z)
        O = np.zeros_like(z)
        for y in (o, (z / km) ** 2):
            # Unknown amplitudes of reflected regular wave at R, material
            # regular wave at S, material decaying at R, vacuum decaying at S.
            M = np.array(
                [
                    [o, -B, -o, O],
                    [b, -y * H * B, y * G, O],
                    [O, o, C, -o],
                    [O, y * J, -y * F * C, hS],
                ]
            )
            rhs = np.array([-o, g, O, O])
            A += np.linalg.solve(M.transpose(2, 0, 1), rhs.T[..., None])[:, 0, 0]
        u, v, t, d = waves(l, z[:, None] * r)
        beta = u / v * (K / I)[:, None] * np.exp(-2 * z[:, None] * (R - r))
        pr = (
            beta * A[:, None] * (t * t - (z[:, None] * r) ** 2 - l * (l + 1)) / (t + d)
        ).sum(0)
        # Static Drude TM only, half weight, regular radial slope l+1.
        pr += 0.5 * l * (r / R) ** (2 * l + 1) / (2 * l + 1)
        p += step * (2 * l + 1) * pr / (8 * np.pi**2 * r**3)
    return 3 * p + np.pi**2 / 15 * theta**4


def evaluate(task):
    nm, t, m = task
    edges = np.array([0.15, 0.225, 0.30])
    means = direct(nm, t, m, edges)
    x, w = unit_rule(24)
    r = np.r_[np.outer(edges, x).ravel(), edges]
    L = nm * 1.0e-9
    bath = np.pi**2 / 15 * (k * 300 * L / (hbar * c)) ** 4
    u, _pr, _pt = medium(0, 0.5, r, L, m, 40, 120, 88, temperature=300, film=t * 1e-9)[
        0
    ]
    u += bath
    w = 3 * w * x * x
    means2 = u[:-3].reshape(3, -1) @ w
    np.testing.assert_allclose(means, means2, atol=5.0e-9, rtol=1.0e-9)
    rows = []
    for i, (radius, z) in enumerate(zip(edges, means)):
        y = u[24 * i : 24 * (i + 1)]
        rows.append(
            {
                "nm": nm,
                "t": t,
                "model": m,
                "r": radius,
                "T": 300,
                "pressure": z,
                "volume": means2[i],
                "residual": z - means2[i],
                "J_m3": z * hbar * c / L**4,
                "negative": np.maximum(-y, 0) @ w,
                "positive": np.maximum(y, 0) @ w,
                "occupied": (y < 0) @ w,
                "edge_u": u[-3 + i],
                "theta_bath": bath,
            }
        )
    return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as pool:
        jobs = product(
            [
                500,
                550,
                600,
                700,
                800,
                900,
                1000,
                1250,
                1500,
                1750,
                2000,
                2500,
                3000,
                5000,
            ],
            [50, 100, 200],
            METALS,
        )
        table(
            Path(sys.argv[1]),
            "radial_check",
            (r for rows in pool.map(evaluate, jobs) for r in rows),
        )
