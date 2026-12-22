"""One-sided shape derivatives, concentric checks and falsification probes."""

import os
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from shell_field import probes

from casimir_search.em.hadamard import Sources, solve
from casimir_search.em.integrate import integrate
from casimir_search.em.mesh import Surface, spherical_shell
from casimir_search.em.offset_charts import chart, nested, ring, ring_target
from casimir_search.em.panels import PanelRule
from casimir_search.em.runtime import CPU
from casimir_search.em.shell import Shell
from casimir_search.em.targets import ASPECTS, sample

C = 0.4
R = np.cbrt(C**3 + 3 * 0.027 / (4 * np.pi)) + 0.35
TARGETS = [
    "ball",
    "cube30",
    "cube45",
    "cube60",
    "cube90",
    *[x for x in ASPECTS if x != "ball"],
    "needle",
    "ring",
]


def layer(n):
    x, w = np.polynomial.legendre.leggauss(n)
    z, wz = np.polynomial.legendre.leggauss(3)
    r = C + 0.5 * (R - 0.35 - C) * (1 + z)
    wr = 0.5 * (R - 0.35 - C) * wz * 4 * np.pi * r * r / 0.027
    a, b, c = np.meshgrid(x, np.pi * np.arange(2 * n) / n, r, indexing="ij")
    u = np.sqrt(1 - a * a)
    p = c[..., None] * np.stack([u * np.cos(b), u * np.sin(b), a], axis=-1)
    weights = w[:, None, None] * np.ones((1, 2 * n, 1)) * wr / (4 * n)
    return p.reshape(-1, 3), weights.ravel()


def panel(rt, a, n, grid, order, cut):
    # Circumscribe the outer sphere and inscribe the inner one.
    xyz = spherical_shell(R, n).triangles
    normal = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])
    plane = np.abs((normal * xyz[:, 0]).sum(1)) / np.linalg.norm(normal, axis=1)
    bodies = [Surface(xyz * (R / plane.min()) * (1 + 1e-13))]
    if a:
        bodies.append(spherical_shell(a, n))
    p, w = layer(grid)
    area = 0
    for b in bodies:
        x, y, z = b.triangles.transpose(1, 0, 2)
        area += 0.5 * np.linalg.norm(np.cross(y - x, z - x), axis=1).sum()
    if area > 18:
        raise ValueError("Surface budget")
    f = integrate(
        bodies,
        p,
        order=order,
        cutoff=cut,
        batch=96,
        runtime=rt,
        panels=PanelRule(6, near=1.5),
        probe_degree=5,
    )
    return {"E": float(w @ f.electric), "B": float(w @ f.magnetic), "area": float(area)}


def geometry(name, a, n, res, grid, depth):
    if name == "hollow":
        sys0 = nested(a, R, n, depth)
        ev = nested(a, R, res, depth).boundary
        p, w = layer(grid)
    elif name == "ring":
        major = 0.69
        r = np.sqrt(0.027 / (2 * np.pi**2 * major))
        sys0 = ring(n, major, r + 0.35, depth)
        ev = ring(res, major, r + 0.35, depth).boundary
        p, w = ring_target(grid, major, r)
    else:
        if name.startswith("cube"):
            side = int(name[4:]) / 100
            s = Shell(side / 2, side)
            p, w = probes(side, grid)
        else:
            s = Shell(0.15, target=name)
            p, w = sample(s, grid)
        p, w = p[w > 0], w[w > 0]
        b = chart(s, n)
        z = b.xyz * (1 + depth) if name != "needle" else b.xyz + depth * 0.55 * b.normal
        sys0 = Sources(b, z)
        ev = chart(s, res)
    if ev.area.sum() >= 18:
        raise ValueError("Surface budget")
    return sys0, p, w, ev


def check(rt):
    sys0, p, w, ev = geometry("ball", 0, 5, 6, 2, 0.48)
    e, g, _ = solve(sys0, p, w, ev, 10, 26, rt)
    return np.r_[e, g.ravel()]


def on_device(ref):
    obs = check(pec_trial.device)
    np.testing.assert_allclose(obs, ref, atol=1e-9, rtol=2e-10)
    return float(np.max(abs(obs - ref)))


def compute(root, key, params):
    name, a, n, res, grid, order, cut, depth = params
    rt = pec_trial.device
    pool = rt.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    if name == "panel":
        values = panel(rt, a, n, grid, order, cut)
    else:
        system, p, w, ev = geometry(name, a, n, res, grid, depth)
        e, g, spec = solve(system, p, w, ev, order, cut, rt)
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
            "inner": float(ev.area[6 * res**2 :] @ v[6 * res**2 :])
            if name == "hollow"
            else None,
        }
    rt.sync()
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
    for n, grid, order, cut in [(2, 4, 26, 36), (3, 7, 36, 48)]:
        for a in (0.0, 0.05, 0.049, 0.025):
            yield f"panel{n}-{a}", ("panel", a, n, 0, grid, order, cut, 0)
    for n, grid, order, cut in [(12, 4, 26, 36), (18, 6, 34, 46)]:
        for a in (0.0, 0.05, 0.049, 0.025):
            yield f"hollow{n}-{a}", ("hollow", a, n, 24, grid, order, cut, 0.42)
    for n, grid, order, cut, depth in [(14, 4, 24, 36, 0.36), (22, 6, 36, 48, 0.38)]:
        for name in TARGETS:
            if name == "ring":
                params = (name, 0, n - 3, 32, min(grid, 4), order, cut, depth)
            else:
                params = (name, 0, n, 40, grid, order, cut, depth)
            yield f"{name}-{n}", params


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with pec_trial.Devices(root) as lab:
        ref = check(CPU)
        trials = [w.submit(on_device, ref) for w in lab.workers]
        print("Pointwise errors", [t.result() for t in trials], flush=True)
        tasks = dict(plan())
        todo = {
            k: (root, k, v)
            for k, v in tasks.items()
            if k not in lab.cache
            or (v[0] != "panel" and not (root / (k + ".npz")).is_file())
        }
        results = lab.batch(list(tasks), todo, compute)
        if set(lab.cache) != set(tasks):
            raise RuntimeError("Plan mismatch")
        print("complete", len(results), flush=True)
