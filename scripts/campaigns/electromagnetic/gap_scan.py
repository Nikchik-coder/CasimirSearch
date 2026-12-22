"""Paired FP64 variable-clearance controls and finite shape search."""

import os
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from shell_field import calibrate

from casimir_search.em.accessible import stress_scores
from casimir_search.em.bowl_sources import open_layer
from casimir_search.em.gap_shapes import boundary, shape
from casimir_search.em.interiors import cube_octant
from casimir_search.em.sources import interior

GAPS = (0.50, 0.35, 0.25, 0.20, 0.15, 0.10, 0.05, 0.025, 0.01, 0.005)
FORMS = (
    "offset",
    "circum",
    "round",
    "square",
    "face",
    "edge",
    "corner",
    "wave",
    "oval",
)


def plan():
    for stage in range(2):
        for h in GAPS:
            for name in FORMS:
                yield f"{name}-{h}-{stage}", (name, h, stage)
        for h in (0.35, 0.25, 0.20, 0.15, 0.10, 0.05):
            for m in (0, 1):
                yield f"bowl{m}-{h}-{stage}", (f"bowl{m}", h, stage)


def setup(name, h, stage):
    if name.startswith("bowl"):
        dx = (0.108, 0.074, 0.069)[stage]
        depth = min((0.14, 0.12, 0.10)[stage], h * 0.82)
        if h < 0.08:
            depth = 0.06
        system, p, w = open_layer(
            70, dx, depth, float(name[-1]) * 0.05, (10, 14, 16)[stage], h=h
        )
        b = system.boundary
        return (
            (b.xyz, b.tangents(), system.external),
            p,
            w * 0.027,
            1.0,
            float(b.area.sum()),
            depth,
        )
    s, scale, A = shape(h, name)
    depth = (0.32, 0.30, 0.22)[stage]
    p, w = cube_octant(0.30, (5, 7, 9)[stage])
    bc = boundary(s, name, (12, 18, 22)[stage], depth)
    return bc, p * scale, w, scale, A, depth


def compute(root, key, params):
    name, h, stage = params
    rt = pec_trial.device
    pool = rt.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    bc, p, w, scale, A, depth = setup(*params)
    order = (24, 36, 48)[stage] + (12 if h <= 0.05 else 0)
    cut = (34, 44, 52)[stage] * (0.35 / h if name.startswith("bowl") else 1)
    result = interior(None, p, None, order, cut, dual=True, runtime=rt, boundary=bc)
    rt.sync()
    t = result.tensor * scale**4
    np.testing.assert_allclose(
        t[:, 0, 0], (result.electric + result.magnetic) * scale**4, rtol=1e-8, atol=2e-8
    )
    if name.startswith("bowl"):
        # Complete four rotations for fixed-direction averages.
        m = np.eye(4)
        m[1:3, 1:3] = [[0, -1], [1, 0]]
        tt = [t]
        for _ in range(3):
            tt.append(m @ tt[-1] @ m.T)
        scores = stress_scores(np.concatenate(tt), np.tile(w * 0.25, 4))
    else:
        scores = stress_scores(t, w, octant=True)
    tmp = root / (key + ".partial")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, t=t, p=p / scale, w=w)
        stream.flush()
        os.fsync(stream.fileno())
    tmp.replace(root / (key + ".npz"))
    return dict(
        key=key,
        name=name,
        h=h,
        stage=stage,
        nodes=len(bc[0]),
        grid=len(p),
        depth=depth,
        order=order,
        cut=cut * scale,
        area=A,
        device=pec_trial.card,
        pool=pool.total_bytes(),
        seconds=perf_counter() - start,
        **scores,
    )


def run(tasks):
    root = Path(sys.argv[1])
    tasks = dict(tasks)
    if "--check" in sys.argv:
        for key, args in tasks.items():
            _bc, p, w, _scale, A, _depth = setup(*args)
            if A > 18 or not np.isclose(w.sum(), 0.027) or not np.isfinite(p).all():
                raise ValueError(key)
        print(len(tasks), "input checks passed")
        return
    with pec_trial.Devices(root) as lab:
        calibrate(lab, ("dual",))
        todo = {
            k: (root, k, v)
            for k, v in tasks.items()
            if k not in lab.cache or not (root / (k + ".npz")).is_file()
        }
        rows = lab.batch(list(tasks), todo, compute)
        if set(lab.cache) != set(tasks):
            raise RuntimeError("Plan mismatch")
        print("complete", len(rows), flush=True)


if __name__ == "__main__":
    run(plan())
