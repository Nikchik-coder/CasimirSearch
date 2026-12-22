"""One-sided shape scans and nested boundary controls on two FP64 workers."""

import os
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from gradient import check, on_device
from gradient_rwg import calibrate, compute_case

from casimir_search.em.convexity import (
    BOWLS,
    BOXES,
    RINGS,
    SOLIDS,
    layer_grid,
    nested_mesh,
    scene,
)
from casimir_search.em.hadamard import solve
from casimir_search.em.offset_charts import nested
from casimir_search.em.runtime import CPU
from casimir_search.em.trace_currents import facets, surface_gradient

C = 0.75
D = np.cbrt(C**3 + 3 * 0.027 / (4 * np.pi))
R = D + 0.35


def setup(name, n, grid, delta):
    if name in ("source", "mesh"):
        pts, wt = layer_grid(C, D, 0, grid)
        if name == "source":
            return (
                nested(delta, R, n, 0.36),
                nested(delta, R, 24, 0.36).boundary,
                0.35,
                pts,
                wt,
            )
        bodies = nested_mesh(delta, R, n)
        lower = 0.35
    else:
        bodies, lower, pts, wt = scene(name, n, grid, delta)
    return bodies, facets(bodies), lower, pts, wt


def plan():
    for stage, order, cut in [(0, 24, 36), (1, 36, 48)]:
        for name, n in (("mesh", 2 + stage), ("source", 14 + 6 * stage)):
            for a in (0.0, 0.2, 0.399, 0.4):
                yield f"{name}-{stage}-{a}", (name, n, 5 + 3 * stage, a, order, cut)
        for group, n, grid in [
            (SOLIDS, 18 + 10 * stage, 5 + 2 * stage),
            (BOXES, 10 + 6 * stage, 4 + stage),
            (RINGS, 10 + 6 * stage, 3 + stage),
            (BOWLS, 14 + 6 * stage, 7 + 4 * stage),
        ]:
            for name in group:
                for shift in (
                    [0.0, 0.01, 0.05] if name in BOWLS and BOWLS[name] < 90 else [0.0]
                ):
                    yield f"{name}-{stage}-{shift}", (name, n, grid, shift, order, cut)


def statistics(ev, g):
    v = g.sum(1)
    r = np.linalg.norm(ev.xyz, axis=1)
    inside = (ev.normal * ev.xyz).sum(1) < 0
    south = inside * np.minimum(0.0, ev.xyz[:, 2] / r) ** 2
    return {
        "area": float(ev.area.sum()),
        "gmin": float(v.min()),
        "gmax": float(v.max()),
        "negative_area": float(ev.area[v < 0].sum()),
        "slope": float(ev.area @ v),
        "inward_face": float(ev.area @ (v * inside)),
        "south": float(ev.area @ (v * south)),
    }


def compute(root, key, params):
    name, n, grid, delta, order, cut = params
    rt = pec_trial.device
    pool = rt.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    bodies, ev, lower, p, w = setup(name, n, grid, delta)
    if ev.area.sum() > 18 or lower < 0.35:
        raise ValueError("Infeasible")
    if name == "source":
        e, g, spec = solve(bodies, p, w, ev, order, cut, rt)
    else:
        e, g, spec = surface_gradient(bodies, p, w, order, cut, rt)
    rt.sync()
    if not np.all(np.isfinite(g)) or not np.all(np.isfinite(spec)):
        raise ArithmeticError("Nonfinite trace")
    temp = root / (key + ".tmp")
    with temp.open("wb") as stream:
        np.savez_compressed(stream, grad=g, spec=spec)
        stream.flush()
        os.fsync(stream.fileno())
    temp.replace(root / (key + ".npz"))
    values = dict(
        clearance=lower,
        facets=len(g),
        probes=len(p),
        E=float(e[0]),
        B=float(e[1]),
        U=float(e.sum()),
        **statistics(ev, g),
    )
    print(key, values, flush=True)
    return dict(
        key=key,
        params=params,
        device=pec_trial.card,
        seconds=perf_counter() - start,
        pool=pool.total_bytes(),
        **values,
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    tasks = dict(plan())
    if "--check" in sys.argv:
        for key, args in tasks.items():
            system, ev, lower, p, w = setup(*args[:4])
            if ev.area.sum() > 18 or len(p) > 1024 or lower < 0.35:
                raise ValueError(key)
        print(len(tasks), "input checks passed")
    else:
        with pec_trial.Devices(root) as lab:
            _, (e, g, _) = compute_case("ball", 4, 2, 10, 26, CPU)
            for test, ref in (
                (calibrate, np.r_[e, g.ravel()]),
                (on_device, check(CPU)),
            ):
                trials = [w.submit(test, ref) for w in lab.workers]
                print("Pointwise errors", [t.result() for t in trials], flush=True)
            todo = {
                k: (root, k, v)
                for k, v in tasks.items()
                if k not in lab.cache or not (root / (k + ".npz")).is_file()
            }
            results = lab.batch(list(tasks), todo, compute)
            if set(lab.cache) != set(tasks):
                raise RuntimeError("Plan mismatch")
            print("complete", len(results), flush=True)
