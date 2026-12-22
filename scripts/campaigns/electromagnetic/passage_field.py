"""Spatial Maxwell tensor, angular convergence and full-ray checks."""

import json
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from passage_gpu import run as profile
from scipy.spatial import cKDTree

from casimir_search.em.bore import shape
from casimir_search.em.ring_current import axial, contour, gauss
from casimir_search.em.ring_tensor import term
from casimir_search.em.runtime import CPU


def calibrate(runtime=CPU):
    return sum(
        term(
            contour("sphere", 120, 58),
            [[0.0, 0.0], [26.0, 12.0]],
            m,
            4,
            10,
            22,
            2,
            22,
            runtime,
        )
        for m in [0, 1, 2]
    )


def check(ref):
    a = calibrate(pec_trial.device)
    np.testing.assert_allclose(a, ref, rtol=2e-6, atol=2e-7)
    return abs(a - ref).max().item()


def probes(name, q):
    # All through-going rays with r<40 at the waist, plus the neighboring field.
    if q == 0:
        r = np.r_[np.arange(0, 40, 4), 39.5]
        z = np.arange(-42, 43, 14)
    else:
        r = np.r_[np.arange(0, 40, 4), 39.5, np.arange(40, 85, 4)]
        z = np.arange(-84, 85, 6)
    points = np.array([[x, y] for y in z for x in r], float)
    line = np.linspace(-184.5, 184.5, 2049)
    A, _ = shape(name, 80, line)
    return points[cKDTree(np.column_stack([A, line])).query(points)[0] > 52]


def run(root, key, name, q, m):
    device = pec_trial.device
    start = perf_counter()
    pool = device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    h, n, ang, deg, probe = [
        (15, 16, 36, 2, 24),
        (10, 21, 44, 3, 32),
        (6, 26, 54, 3, 40),
    ][q]
    pts = contour(name, 80, h)
    if m == -1:
        # Compactify each semi-infinite lead independently.
        u, v = gauss(84)
        z = 184.5 + 70 * u / (1 - u)
        w = 70 * v / (1 - u) ** 2
        a, b = gauss(156)
        field = axial(
            pts, np.r_[-z[::-1], 369 * a - 184.5, z], 36, 26, ang, deg, device
        )
        result = np.array(
            [field[:84] @ w[::-1], 369 * b @ field[84:-84], field[-84:] @ w]
        )
    else:
        rz = probes(name, q)
        result = np.column_stack([rz, term(pts, rz, m, n, 19, ang, deg, probe, device)])
    device.sync()
    pec_trial.store_field(root, key, result)
    row = {
        "key": key,
        "name": name,
        "q": q,
        "m": m,
        "seconds": perf_counter() - start,
        "device": pec_trial.card,
        "pool": pool.total_bytes(),
    }
    print(key, len(result), row["seconds"], row["pool"], flush=True)
    return row


def campaign(lab):
    prev = lab.root.parent / "passage-de-01"
    elite = json.loads((prev / "names.json").read_text())
    extra = [
        r["name"]
        for l in (prev / "cache.jsonl").read_text().splitlines()
        for r in json.loads(l)
        if r["q"] == 2 and r["name"] not in elite
    ]

    def stage(names, q, modes):
        jobs = {f"{s}.{q}.{m}": (s, q, m) for s in names for m in modes}
        todo = {k: (lab.root, k, *p) for k, p in jobs.items() if k not in lab.cache}
        lab.batch(list(jobs), todo, run)

    stage(elite, 2, [-1])
    variants = {
        f"lip{d}": ("sphere", d, 3, "Al", 0)
        for d in [40, 60, 200, 215, 220, 222, 224, 225, 230]
    }
    lab.batch(
        list(variants),
        {k: (lab.root, k, *p) for k, p in variants.items() if k not in lab.cache},
        profile,
    )
    stage(elite, 1, range(8))
    stage(elite, 2, range(11))
    stage(elite + extra, 0, range(6))
    print("Finished", len(lab.cache), flush=True)


if __name__ == "__main__":
    with pec_trial.Devices(Path(sys.argv[1])) as lab:
        ref = calibrate()
        checks = [w.submit(check, ref) for w in lab.workers]
        print("Calibration", ref, [x.result() for x in checks], flush=True)
        campaign(lab)
