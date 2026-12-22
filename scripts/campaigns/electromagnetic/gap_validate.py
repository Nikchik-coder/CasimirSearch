"""Independent current discretization, topology controls and smaller source offsets."""

import os
import sys
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import gap_scan
import numpy as np
import pec_trial
from shell_field import calibrate, probes

from casimir_search.em.accessible import stress_scores
from casimir_search.em.convexity import bowl, layer_grid, nested_mesh
from casimir_search.em.gap_shapes import shape
from casimir_search.em.integrate import integrate
from casimir_search.em.panels import PanelRule
from casimir_search.em.shell import build
from casimir_search.em.trace_currents import facets


def plan():
    for stage in range(2):
        for a in (0, 490, 550):
            yield f"wall{a}-0.2-{stage}", (f"wall{a}", 0.20, stage)
        for h in (0.25, 0.2, 0.15, 0.1):
            for m in (0, 1):
                yield f"lip{m}-{h}-{stage}", (f"lip{m}", h, stage)
        for h in (0.25, 0.2, 0.15, 0.1):
            for name in (
                ("whole", "port", "seam", "ripple")
                if h >= 0.15
                else ("whole", "ripple")
            ):
                yield f"{name}-{h}-{stage}", (name, h, stage)
        for name in ("whole", "ripple", "corner_lift", "face_lift", "box"):
            yield f"{name}-0.05-{stage}", (name, 0.05, stage)
    for h in (0.15, 0.10, 0.05, 0.025):
        for name in ("offset", "wave", "face", "corner", "square", "circum"):
            yield f"{name}-{h}-2", (name, h, 2)


def setup(name, h, stage):
    scale = 1.0
    grid = (7, 10)[stage]
    if name.startswith("wall"):
        c = 0.75
        d = np.cbrt(c**3 + 3 * 0.027 / (4 * np.pi))
        bodies = nested_mesh(int(name[4:]) / 1000, d + h, 2 + stage)
        p, w = layer_grid(c, d, 0, grid)
        lower = h
    elif name.startswith("lip"):
        surf, lower, p, w = bowl(70, (14, 20)[stage], grid, 0.05 * int(name[-1]), gap=h)
        bodies = [surf]
    else:
        s, scale, _ = shape(
            h,
            {"ripple": "wave", "corner_lift": "corner", "face_lift": "face"}.get(
                name, "offset"
            ),
        )
        if name == "box":
            s = replace(s, k=s.side / 2 + 0.35)
        if name == "port":
            s = replace(s, port=0.08 * scale, refit=True)
        if name == "seam":
            s = replace(s, gap=0.04 * scale, refit=True)
        n = (10, 14)[stage] if name == "port" else (12, 18)[stage]
        bodies, info = build(s, n, flip=bool(stage), unit_length=1 / scale)
        lower = info["clearance"] / scale
        p, w = probes(s.side, ((6, 8) if h < 0.1 else (4, 6))[stage])
        p, w = p[:-4], w[:-4]
    b = facets(bodies)
    A = float(b.area.sum() / scale**2)
    if lower < h - 1e-9 or A > 18 or len(b.xyz) > 4096:
        raise ValueError(name, h, lower, A, len(b.xyz))
    return bodies, p, w * 0.027, scale, A


def compute(root, key, params):
    name, h, stage = params
    if stage == 2:
        return gap_scan.compute(root, key, params)
    rt = pec_trial.device
    pool = rt.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    bodies, p, w, scale, A = setup(*params)
    order = (24, 36)[stage]
    cut = (12, 16)[stage] / h
    result = integrate(
        bodies,
        p,
        order=order,
        cutoff=cut / scale,
        runtime=rt,
        panels=PanelRule(5, near=1.5),
        probe_degree=5,
        batch=96,
    )
    rt.sync()
    t = result.tensor * scale**4
    np.testing.assert_allclose(
        t[:, 0, 0], (result.electric + result.magnetic) * scale**4, rtol=1e-8, atol=2e-8
    )
    scores = stress_scores(t, w)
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
        nodes=sum(len(x.triangles) for x in bodies),
        grid=len(p),
        depth=0.0,
        order=order,
        cut=cut,
        area=A,
        device=pec_trial.card,
        pool=pool.total_bytes(),
        seconds=perf_counter() - start,
        **scores,
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    tasks = dict(plan())
    if "--check" in sys.argv:
        for args in tasks.values():
            (gap_scan.setup if args[-1] == 2 else setup)(*args)
        print(len(tasks), "input checks passed")
    else:
        with pec_trial.Devices(root) as lab:
            calibrate(lab, ("rwg", "dual"))
            todo = {
                k: (root, k, v)
                for k, v in tasks.items()
                if k not in lab.cache or not (root / (k + ".npz")).is_file()
            }
            rows = lab.batch(list(tasks), todo, compute)
            if set(lab.cache) != set(tasks):
                raise RuntimeError("Plan mismatch")
            print("complete", len(rows), flush=True)
