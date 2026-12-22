"""Repeat the full boundary map with charge-conforming Galerkin currents."""

import os
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from gradient import TARGETS, probes, ring_target, sample

from casimir_search.em.runtime import CPU
from casimir_search.em.shell import Shell, build
from casimir_search.em.trace_currents import facets, surface_gradient, torus


def compute_case(name, n, grid, order, cut, rt):
    if name == "ring":
        major = 0.69
        r = np.sqrt(0.027 / (2 * np.pi**2 * major))
        bodies = [torus(major, r + 0.35, n)]
        p, w = ring_target(grid, major, r)
    else:
        if name.startswith("cube"):
            side = int(name[4:]) / 100
            s = Shell(side / 2, side)
            p, w = probes(side, grid)
        else:
            s = Shell(0.15, target=name)
            p, w = sample(s, grid)
        bodies, _ = build(s, n)
        p, w = p[w > 0], w[w > 0]
    ev = facets(bodies)
    if ev.area.sum() > 18:
        raise ValueError("Material area")
    return ev, surface_gradient(bodies, p, w, order, cut, rt)


def calibrate(ref):
    _, (e, g, _) = compute_case("ball", 4, 2, 10, 26, pec_trial.device)
    obs = np.r_[e, g.ravel()]
    np.testing.assert_allclose(obs, ref, atol=1e-9, rtol=2e-10)
    return float(np.max(abs(obs - ref)))


def compute(root, key, params):
    rt = pec_trial.device
    pool = rt.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    ev, (e, g, spec) = compute_case(*params, rt)
    rt.sync()
    if not np.all(np.isfinite(g)):
        raise ArithmeticError("Nonfinite trace")
    temp = root / (key + ".tmp")
    with temp.open("wb") as stream:
        np.savez_compressed(
            stream, xyz=ev.xyz, normal=ev.normal, area=ev.area, grad=g, spec=spec
        )
        stream.flush()
        os.fsync(stream.fileno())
    temp.replace(root / (key + ".npz"))
    v = g.sum(1)
    values = {
        "E": float(e[0]),
        "B": float(e[1]),
        "area": float(ev.area.sum()),
        "gmin": float(v.min()),
        "gmax": float(v.max()),
        "slope": float(ev.area @ v),
    }
    print(key, values, flush=True)
    return dict(
        key=key,
        params=params,
        device=pec_trial.card,
        seconds=perf_counter() - start,
        pool=pool.total_bytes(),
        **values,
    )


def plan():
    for n, grid, order, cut in [(12, 4, 24, 36), (18, 6, 36, 48)]:
        for name in TARGETS:
            if name == "ring":
                params = (name, 10 if n == 12 else 16, 4, order, cut)
            else:
                params = (name, n, grid, order, cut)
            yield f"{name}-{n}", params
    yield "needle-8", ("needle", 18, 8, 36, 48)
    yield "cube90-8", ("cube90", 18, 8, 36, 48)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with pec_trial.Devices(root) as lab:
        _, (e, g, _) = compute_case("ball", 4, 2, 10, 26, CPU)
        trials = [w.submit(calibrate, np.r_[e, g.ravel()]) for w in lab.workers]
        print("Pointwise errors", [t.result() for t in trials], flush=True)
        tasks = dict(plan())
        todo = {
            k: (root, k, v)
            for k, v in tasks.items()
            if k not in lab.cache or not (root / (k + ".npz")).is_file()
        }
        results = lab.batch(list(tasks), todo, compute)
        print("complete", len(results), flush=True)
