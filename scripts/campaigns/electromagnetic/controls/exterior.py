"""Passive exterior comparison at positive Matsubara frequencies, 300 K."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from check_voids import waves
from laminates import METALS, table
from scipy.constants import c, hbar, k
from scipy.ndimage import label

from casimir_search.em.films import dispersion
from casimir_search.em.radial_medium import medium


def bounds(job):
    nm, film, mat, q = job
    r = np.array([0.15, 0.225, 0.30])
    L = nm * 1.0e-9
    theta = k * 300 * L / (hbar * c)
    step = 2 * np.pi * theta
    z = np.arange(step, (52, 86)[q], step)
    km = np.sqrt(z * z + dispersion(z, L, mat)[0])
    R = 0.5
    S = 0.5 + film / nm
    base = np.zeros((2, len(r)))
    change = np.zeros_like(base)
    static = np.zeros_like(r)
    for l in range(1, (24, 38)[q] + 1):
        I, K, b, g = waves(l, z * R)
        hS = waves(l, z * S)[3]
        ir, kr, H, G = waves(l, km * R)
        js, ks, J, F = waves(l, km * S)
        P = np.exp(-2 * km * (S - R)) * ir / js * ks / kr
        u, v, t, d = waves(l, z[:, None] * r)
        beta = u / v * (K / I)[:, None] * np.exp(-2 * z[:, None] * (R - r))
        fac = 3 * step * (2 * l + 1) / (8 * np.pi**2 * r**3)
        density = fac * beta * (t * t - (z[:, None] * r) ** 2 - l * (l + 1)) / (t + d)
        if density.min() < 0:
            raise ValueError("Check regular wave slope")
        for j, y in enumerate([1, (z / km) ** 2]):

            def reflect(Z, y=y, H=H, G=G, b=b, g=g):
                load = y * (G - H * Z) / (1 + Z)
                return (load - g) / (load + b)

            free = reflect(P * (y * F - hS) / (y * J + hS))
            cap = reflect(P * F / J if j else -P)
            add = -(cap - free)
            if np.min(add * (1 if j else -1)) < -2e-14:
                raise ValueError("mismatch")
            base[j] -= free @ density
            change[j] += add @ density
        static += 0.5 * fac * l * (r / R) ** (2 * l + 1) / (2 * l + 1)
    U = base.sum(0) + static + np.pi**2 * theta**4 / 15
    f = hbar * c / L**4
    return [
        {
            "nm": nm,
            "t": film,
            "model": mat,
            "q": q,
            "r": x,
            "T": 300,
            "TE": base[0, i],
            "TM": base[1, i],
            "static": static[i],
            "mean": U[i],
            "TE_shift": change[0, i],
            "TM_shift": change[1, i],
            "low": f * (U[i] + change[0, i]),
            "high": f * (U[i] + change[1, i]),
            "isolated": f * U[i],
        }
        for i, x in enumerate(r)
    ]


def profile(nm, t, m, T):
    L = nm * 1.0e-9
    bath = np.pi**2 / 15 * (k * T * L / (hbar * c)) ** 4
    r = np.linspace(0.00001, 0.30, 241)
    u, pr, pt = np.hstack(
        [
            medium(0, 0.5, group, L, m, 40, 120, 88, temperature=T, film=t * 1e-9)[0]
            for group in np.array_split(r, 7)
        ]
    )
    f = hbar * c / L**4
    return np.column_stack(
        [r, f * (u + bath), f * (pr + bath / 3), f * (pt + bath / 3)]
    )


def regions(fields, tag):
    for n in (61, 101, 151):
        x = np.linspace(-0.30, 0.30, n)
        d2 = np.square(x)
        R = np.sqrt(d2[None, None, :] + d2[None, :, None] + d2[:, None, None])
        u, a, b = [np.interp(R, fields[:, 0], y) for y in fields[:, 1:].T]
        null = u + b + (a - b) * d2 / np.maximum(R**2, 1.0e-30)
        for radius in (0.15, 0.225, 0.30):
            active = R <= radius + 1e-10
            for key, score in (("T00", u), ("null_z", null)):
                cluster, count = label(active & (score < 0))
                sizes = np.bincount(cluster.ravel())[1:]
                yield {
                    "case": tag,
                    "n": n,
                    "mask": radius,
                    "quantity": key,
                    "components": count,
                    "occupied": sizes.sum() / active.sum(),
                    "largest": sizes.max(initial=0) / active.sum(),
                    "min_value": score[active].min(),
                    "max_value": score[active].max(),
                }


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with ProcessPoolExecutor(6) as pool:
        jobs = product((500, 1000, 2000, 5000), (50, 100, 200), METALS, (0, 1))
        table(root, "exterior", (r for rows in pool.map(bounds, jobs) for r in rows))
    fields = {
        m + str(nm): profile(nm, 50, m, 300) for m in METALS for nm in (500, 1000)
    }
    np.savez_compressed(root / "radial_map.npz", **fields)
    table(root, "regions", (r for tag, a in fields.items() for r in regions(a, tag)))
