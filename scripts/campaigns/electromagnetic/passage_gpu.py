"""Independent surface-current refinement and axial signed integrals."""

import csv
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from scipy.integrate import simpson

from casimir_search.em.bore import scores
from casimir_search.em.ring_current import axial, contour
from casimir_search.em.runtime import CPU

RULES = [
    (20, 14, 32, 2),
    (11, 20, 40, 3),
    (6, 26, 54, 3),
    (4, 36, 64, 3),
    (3, 42, 76, 4),
]


def grid():
    # The outer integral is resolved to 40 microns beyond each entrance.
    u = np.r_[np.linspace(0, 184.5, 124), 184.5 + np.geomspace(0.5, 40000, 144)]
    return np.r_[-u[:0:-1], u]


def calibrate(runtime=CPU):
    return axial(
        contour("sphere", 120, 58), np.array([0.0, 56.0, 173.0]), 6, 12, 24, 2, runtime
    )


def check(ref):
    a = calibrate(pec_trial.device)
    np.testing.assert_allclose(a, ref, rtol=2e-7, atol=2e-8)
    return abs(a - ref).max().item()


def run(root, key, name, hole, level, metal, T):
    device = pec_trial.device
    pool = device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    h, n, angles, deg = RULES[level]
    pts = contour(name, hole, h)
    z = grid()
    field = axial(
        pts,
        z,
        n,
        max(11, (1600 if level < 3 else 2050) / hole),
        angles,
        deg,
        device,
        metal,
        T,
    )
    left = z <= -184.5
    right = z >= 184.5
    tails = [simpson(field[i], x=z[i]) for i in [left, right]]
    row = scores(z, field, 369, tails)
    device.sync()
    pec_trial.store_field(root, key, np.column_stack([z, field]))
    row = {k: float(v) for k, v in row.items()}
    row.update(
        key=key,
        name=name,
        hole=hole,
        q=level,
        metal=metal,
        T=T,
        panels=len(pts),
        seconds=perf_counter() - start,
        device=pec_trial.card,
        pool=pool.total_bytes(),
    )
    print(
        key,
        name,
        hole,
        level,
        row["local"],
        row["complete"],
        row["seconds"],
        row["pool"],
        flush=True,
    )
    return row


def campaign(lab):
    def stage(params):
        jobs = {"_".join(map(str, p)): p for p in params}
        pending = {k: (lab.root, k, *p) for k, p in jobs.items() if k not in lab.cache}
        return lab.batch(list(jobs), pending, run)

    def leaders(data):
        return list(
            dict.fromkeys(
                (
                    min(data, key=lambda d: sign * d[k])["name"]
                    for k, sign in [
                        ("local", 1),
                        ("negative", -1),
                        ("longest", -1),
                        ("window", 1),
                    ]
                )
            )
        )

    with (lab.root.parent / "passage-evolve-01" / "scan.csv").open() as f:
        names = [r["name"] for r in csv.DictReader(f) if r["q"] == "2"]
    for q in (0, 1, 2):
        data = stage(
            [(name, 80, q, "Al", 0) for name in names]
            + [
                ("sphere", h, q, "Al", 0)
                for h in (80, 100, 120, 150, 180, 210, 240, 270, 300, 335)
            ]
            + [
                (name, h, q, "Al", 0)
                for name in ("wave", "tube", "skew")
                for h in (100, 160)
            ]
        )
    checks = [("sphere", 80), ("sphere", 120), ("sphere", 210)] + [
        (s, 80) for s in leaders(data)
    ]
    stage((s, d, 3, "Al", 0) for s, d in checks)
    stage(
        (s, d, 2, m, T)
        for s, d in checks
        for m, T in [
            ("Ag", 0),
            ("Au", 0),
            ("PEC", 0),
            ("Al", 4),
            ("Al", 77),
            ("Al", 300),
        ]
    )
    print("Finished", len(lab.cache), flush=True)


if __name__ == "__main__":
    with pec_trial.Devices(Path(sys.argv[1])) as lab:
        ref = calibrate()
        checks = [w.submit(check, ref) for w in lab.workers]
        print("Calibration", ref, [x.result() for x in checks], flush=True)
        campaign(lab)
