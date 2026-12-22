"""Transverse correlations and finite-waist sensitivity on open tunnels."""

import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from light_rays import write
from scipy.integrate import simpson
from scipy.interpolate import PchipInterpolator

from casimir_search.em.optics import INDEX, phase_time, polarized, segment
from casimir_search.em.passage import Section, solve
from casimir_search.em.tunnels import OUTER, bore

MODELS = (
    ("40_112_188_193_172_42_87", 388, "Al"),
    ("cosine", 320, "PEC"),
    ("ripple_1_0.02", 125, "PEC"),
)
MODES = 10


def mesh(name, L, q):
    h, n, far = [(5, 29, 3200), (3.5, 32, 3600)][q]
    r = np.linspace(0, OUTER, round(OUTER / h) + 1)
    r[np.argmin(abs(r - 40))] = 40
    while r[-1] < far:
        r = np.r_[r, r[-1] + h + 0.35 * (r[-1] - OUTER)]
    z = np.linspace(-L / 2, L / 2, 1 + 2 * int(np.ceil(L / (2 * h))))
    a = bore(name, (z[1:] + z[:-1]) / (2 * L) + 0.5)
    outside = np.geomspace(0.25, 400, 65)
    return (
        r,
        (np.diff(z), a, np.full_like(a, OUTER)),
        n,
        outside,
        np.r_[-outside[::-1] - L / 2, z, outside + L / 2],
    )


def solve_one(job):
    index, q, m = job
    name, L, metal = MODELS[index]
    r, profile, n, out, _ = mesh(name, L, q)
    # 40 nm clear radius. Avoid probing near the metal.
    x = np.arange(0.0, 31)
    f, _ = solve(
        Section(r, m),
        profile,
        n,
        23,
        metal=metal,
        radii=x,
        axis_only=False,
        outside=out,
    )
    return f[:, :, [0, 1, 4, 5]]


def reduction(total, z, x, L, waist):
    # Paraxial intensity diagnostic only. Local direction held axial.
    u = total[:, :, :2]
    v = total[:, :, 2:]
    I = np.eye(2)
    effective = polarized(u[..., None, :] * I, v[..., None, :] * I).mean(-1)
    np.testing.assert_allclose(effective, total.sum(-1) * INDEX, rtol=1e-10, atol=1e-39)
    if not waist:
        return effective[:, 0] / INDEX, 0
    wavelength = 0.2
    w = waist * np.hypot(1, z * wavelength / (np.pi * waist**2))
    density = 4 * x * np.exp(-2 * (x / w[:, None]) ** 2) / w[:, None] ** 2
    return simpson(density * effective, x=x, axis=1) / simpson(
        density, x=x, axis=1
    ) / INDEX, np.exp(-2 * (x[-1] / w.max()) ** 2)


def run(root):
    results = []
    samples = []
    jobs = product(range(len(MODELS)), range(2), range(MODES))
    with ProcessPoolExecutor(12) as pool:
        responses = pool.map(solve_one, jobs)
        for i, (name, L, metal) in enumerate(MODELS):
            for q in range(2):
                z = mesh(name, L, q)[-1]
                cumulative = 0
                for m in range(MODES):
                    cumulative = cumulative + next(responses)
                    if m not in (5, 9):
                        continue
                    for waist in (0, 8, 12):
                        f, tail = reduction(cumulative, z, np.arange(31.0), L, waist)
                        a, b, advance = segment(z, f, L)
                        p = PchipInterpolator(z, f)
                        row = {
                            "name": name,
                            "L": L,
                            "metal": metal,
                            "level": q,
                            "m_max": m,
                            "waist": waist,
                            "omitted_weight": tail,
                            "min_N": f[abs(z) <= L / 2].min(),
                            "start_nm": a,
                            "end_nm": b,
                            "advance_s": phase_time(advance),
                            "body_s": phase_time(p.integrate(-L / 2, L / 2)),
                            "padded_s": phase_time(p.integrate(z[0], z[-1])),
                        }
                        results.append(row)
                        if m == 9:
                            samples.extend(
                                {
                                    "name": name,
                                    "level": q,
                                    "waist": waist,
                                    "z": x,
                                    "N": y,
                                }
                                for x, y in zip(z, f, strict=True)
                            )
                        if waist == 12:
                            print(name, q, m, row["advance_s"], row["padded_s"])
                np.save(root / f"tensor-{i}-{q}.npy", cumulative)
    write(root, "beam", results)
    write(root, "beam_samples", samples)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
