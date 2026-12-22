"""Adaptive meridian search for positive compensation and spatial extent."""

import json
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from passage_gpu import calibrate, check

from casimir_search.em.ring_current import axial
from casimir_search.em.tunnels import FAMILIES, OUTER, SCALES, D, bore, record

RULES = [(20, 14, 34, 2), (11, 22, 44, 3), (6, 30, 54, 3), (3.5, 40, 70, 3)]


def tube(name, L, h):
    t = np.linspace(0, 1, 4097)
    inner = np.column_stack([bore(name, t), L * (t - 0.5)])
    ends = np.array([inner[-1], [OUTER, L * 0.5], [OUTER, -L * 0.5], inner[0]])

    def cut(line):
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(line, axis=0), axis=1))]
        x = np.linspace(0, s[-1], 1 + int(np.ceil(s[-1] / h)))[:-1]
        return np.column_stack([np.interp(x, s, y) for y in line.T])

    return np.vstack([cut(inner)] + [cut(ends[i : i + 2]) for i in range(3)]) / 100


def grade(name, L, q):
    # Equal arc relative to radius, denser near both mouths.
    t = np.linspace(0, 1, 8193)
    r = bore(name, t)
    z = L * (t - 0.5)
    ds = np.hypot(np.diff(r), np.diff(z))
    s = np.r_[0, np.cumsum(ds / ((r[1:] + r[:-1]) * 0.5))]
    n = min(1280, int(np.ceil(s[-1] / [0.26, 0.19, 0.132, 0.093][q])))
    u = np.interp(np.arange(n) * s[-1] / n, s, t)
    inner = np.column_stack([bore(name, u), L * (u - 0.5)])

    def side(x, y, h):
        return np.linspace(
            x, y, int(np.ceil(np.linalg.norm(np.subtract(y, x)) / h)), endpoint=False
        )

    A = [OUTER, L / 2]
    B = [OUTER, -L / 2]
    h = RULES[q][0]
    return (
        np.vstack(
            [
                inner,
                side([r[-1], L / 2], A, h),
                side(A, B, max(h * 2, L / 230)),
                side(B, [r[0], -L / 2], h),
            ]
        )
        / 100
    )


def run(root, key, name, scale, q, metal, T, graded=False):
    device = pec_trial.device
    pool = device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    h, n, a, g = RULES[q]
    L = scale * D
    pts = (
        grade(name, L, q)
        if graded
        else tube(name, L, max(h, L / (370 if q == 0 else 680)))
    )
    x = np.geomspace(0.25, 80000, 132)
    z = np.r_[
        -x[::-1] - L / 2,
        np.linspace(-L / 2, L / 2, 1 + 2 * max(65, min(720, int(L / 4)))),
        x + L / 2,
    ]
    f = axial(pts, z, n, 24 if q < 2 else 29, a, g, device, metal, T)
    r = record(name, scale, q, metal, T, 0, z, f)
    device.sync()
    pec_trial.store_field(root, key, np.column_stack([z, f]))
    r.update(
        key=key,
        seconds=perf_counter() - start,
        device=pec_trial.card,
        pool=pool.total_bytes(),
        panels=len(pts),
    )
    print(
        key, r["local"], r["longest"], r["ratio"], r["seconds"], r["pool"], flush=True
    )
    return r


def loss(r):
    if r["negative"] < 10 or r["amount"] < 1:
        return [1e6 - r["negative"]] * 3
    return [r["ratio"], -r["longest"], -r["repay"] if r["repay"] else 1e5]


def campaign(lab):
    def stage(pairs, q, metal="Al", T=0):
        params = [(*p, q, metal, T) for p in pairs]
        jobs = {"-".join(map(str, p)): p for p in params}
        needed = {k: (lab.root, k, *p) for k, p in jobs.items() if k not in lab.cache}
        return lab.batch(list(jobs), needed, run)

    def leaders(data, n):
        return list(
            dict.fromkeys(
                (r["name"], r["scale"])
                for i in range(3)
                for r in sorted(data, key=lambda r: loss(r)[i])[:n]
            )
        )

    short = [(s, k) for k in (4, 6, 8, 10, 12, 16) for s in FAMILIES]
    stage(short, 0)
    rng = np.random.default_rng(1408)
    lo = np.array([40] * 6 + [40])
    hi = np.array([196] * 6 + [160])
    pop = rng.integers(lo, hi + 1, size=(3, 14, 7))
    pop[:, 0] = [117, 185, 158, 188, 128, 40, 80]
    pop[:, 1] = [142, 173, 165, 175, 145, 86, 85]
    pop[:, 2] = [110, 160, 169, 161, 110, 40, 93]
    best = np.full((3, 14), np.inf)
    for it in range(17):
        trial = pop.copy()
        pairs = []
        for i in range(3):
            for j in range(14):
                if it:
                    a, b, c = rng.choice(np.delete(np.arange(14), j), 3, replace=False)
                    base = pop[i, a if it < 9 else best[i].argmin()]
                    v = (
                        base
                        + rng.uniform(0.25, 0.9) * (pop[i, b] - pop[i, c])
                        + rng.normal(0, 2, 7)
                    )
                    trial[i, j] = np.clip(
                        np.where(rng.random(7) < 0.8, v, pop[i, j]).round(), lo, hi
                    )
                u = trial[i, j]
                pairs.append(("_".join(map(str, [40, *u[:6]])), float(u[-1] / 10)))
        lookup = {(r["name"], r["scale"]): loss(r) for r in stage(pairs, 0)}
        for i in range(3):
            costs = np.array([lookup[p][i] for p in pairs[14 * i : 14 * i + 14]])
            mask = costs < best[i]
            pop[i, mask] = trial[i, mask]
            best[i, mask] = costs[mask]
        print("generation", it, len(lab.cache), best.min(1), flush=True)
    data = list(lab.cache.values())
    for q, n in [(1, 15), (2, 6), (3, 3)]:
        data = stage(leaders(data, n), q)
    elite = leaders(data, 1)
    (lab.root / "names.json").write_text(json.dumps(elite))
    for T in (4, 77, 300):
        stage(elite, 2, "Al", T)
    stage(elite, 3, "PEC")
    for mat in ("Al", "PEC"):
        stage([(name, k) for name in FAMILIES for k in SCALES if k <= 32], 1, mat)
        stage(
            [
                (name, k)
                for name in ("straight", "spline", "cosine")
                for k in SCALES
                if k > 32
            ],
            0,
            mat,
        )
    print("Finished", len(lab.cache), elite, flush=True)


if __name__ == "__main__":
    with pec_trial.Devices(Path(sys.argv[1])) as lab:
        ref = calibrate()
        checks = [w.submit(check, ref) for w in lab.workers]
        print("Calibration", ref, [x.result() for x in checks], flush=True)
        campaign(lab)
