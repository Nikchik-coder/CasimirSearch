"""Two-level closed cells, connected cavities and matched interior segments."""

import os
import sys
from itertools import permutations
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

import numpy as np
import pec_trial
from shell_field import calibrate, probes

from casimir_search.em.accessible import pec_floor, stress_scores
from casimir_search.em.cells import (
    NAMES,
    boundary,
    channel,
    dent,
    fan,
    planes,
    vertices,
    volume,
)
from casimir_search.em.enclosure import area
from casimir_search.em.integrate import integrate
from casimir_search.em.panels import PanelRule
from casimir_search.em.targets import sample

CHAIN = [(i, 0, 0) for i in range(3)]
NETWORKS = {
    "pair": CHAIN[:2],
    "trio": CHAIN,
    "stagger": CHAIN,
    "loop": [(i, j, 0) for i in range(2) for j in range(2)],
    "tripod": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
}


def plan():
    for stage in range(2):
        for name in NAMES + ("a150", "a152", *(f"disorder{i}" for i in range(4))):
            for r in (0, 0.175, 0.35) if name in NAMES[:-1] else (0,):
                yield f"{name}-{r}-{stage}", (name, r, stage)
        for name in NETWORKS:
            for width in (0.2, 0.4, 0.6) if name in ("pair", "trio") else (0.4,):
                yield f"{name}-{width}-{stage}", (name, width, stage)
        for n in (6, 8, 10, 12):
            yield f"sealed-{n}-{stage}", ("sealed", n, stage)


def target(v, fine):
    # Positive tetrahedron rules of degree two and five.
    coords = []
    weights = []
    for a, b, w in (
        [
            (0.3108859192633006, 0.067342242210893, 0.112687925718016),
            (0.0927352503108912, 0.7217942490673264, 0.073493043116362),
            (0.0455037041256496, 0.4544962958743504, 0.042546020777754),
        ]
        if fine
        else [(0.1381966011250105, 0.5854101966249685, 0.25)]
    ):
        orbit = sorted(set(permutations([a, a, b, b if w < 0.05 else a])))
        coords.extend(orbit)
        weights.extend([w] * len(orbit))
    t = fan(0.3 * v)
    w = (abs(np.linalg.det(t))[:, None] / 6 * np.array(weights)).ravel()
    np.testing.assert_allclose(w.sum(), volume(t))
    return (np.array(coords)[:, 1:] @ t).reshape(-1, 3), w


def setup(name, r, stage, compact=False):
    parts = {}
    shape = {}

    def add(key, p, w):
        if len(p) != len(w):
            raise ValueError(key)
        parts[key] = (p, w)

    if name in NETWORKS or name == "sealed":
        sites = NETWORKS.get(name, [(0, 0, 0)])
        n = (
            int(r)
            if name == "sealed"
            else (
                (8, 12) if len(sites) == 2 else ((6, 10) if len(sites) == 3 else (6, 8))
            )[stage]
        )
        if compact and name != "sealed":
            n = (6, 8)[stage] if len(sites) == 2 else (4, 6)[stage]
        b = channel(sites, n, 0 if name == "sealed" else r, name == "stagger")
        p, w = probes(0.30, (3, 5)[stage])
        for i, s in enumerate(sites):
            add(f"cell{i}", p[:-4] + np.array(s) * 1.2, w[:-4] * 0.027)
        if name in ("pair", "trio", "stagger", "loop", "tripod") and (
            name != "stagger" or r > 0.2
        ):
            end = (len(sites) - 1 if name == "trio" or name == "stagger" else 1) * 1.2
            x, w = np.polynomial.legendre.leggauss((12, 24)[stage])
            edges = np.arange(0, end + 0.05, 0.1)
            u = (edges[:-1, None] + 0.05 * (1 + x)).ravel()
            add(
                "ray",
                np.column_stack([u, 0 * u, 0 * u]),
                np.tile(0.05 * w, len(edges) - 1),
            )
        shape.update(subdiv=n)
    else:
        n = (8, 10 if compact else 13)[stage]
        if name == "dent":
            b = dent((7, 9 if compact else 11)[stage])
            scale = 1.0
        else:
            v = vertices(name)
            b, scale = boundary(v, r, n)
            add("target", *target(v, stage))
            if r == 0:
                eq = planes(v)
                # Probes .16 from supporting planes near a face, edge and corner.
                xyz = []
                for k in (1, 2, 3):
                    a = v[0]
                    if k == 1:
                        e = eq[abs(eq[:, :3] @ a + eq[:, 3]) < 1e-8][0]
                        a = v[abs(v @ e[:3] + e[3]) < 1.0e-8].mean(0)
                    if k == 2:
                        dist = np.linalg.norm(v - a, axis=1)
                        a = (a + v[1 + dist[1:].argmin()]) / 2
                    f = np.max((eq[:, :3] @ a) / (-eq[:, 3] - 0.16))
                    xyz.append(a / f)
                add("features", np.array(xyz), np.ones(3))
        p, w = sample(
            SimpleNamespace(target="ball", side=(4 * np.pi / 3) ** (1 / 3) * 0.15),
            (3, 5)[stage],
        )
        add("ball", p[:-4], w[:-4] * 4 * np.pi / 3 * 0.15**3)
        shape.update(
            dilation=scale,
            volume=volume(b.triangles),
            span=float(np.ptp(b.triangles.reshape(-1, 3), axis=0).max()),
        )
    return b, parts, shape


def check(b):
    t = b.triangles
    if len(t) > 4232:
        raise ValueError(len(t))
    _, i = np.unique(t.reshape(-1, 3), axis=0, return_inverse=True)
    f = i.reshape(-1, 3)
    edges = np.sort(np.stack([f, np.roll(f, 1, axis=1)], axis=-1).reshape(-1, 2), 1)
    if not np.all(np.unique(edges, axis=0, return_counts=True)[1] == 2):
        raise ValueError("Unsealed mesh")
    a, b, c = t.transpose(1, 0, 2)
    if np.min(np.linalg.norm(np.cross(b - a, c - a), axis=1)) < 1e-10:
        raise ValueError("Flat triangle")


def compute(root, key, params, cpu=False):
    name, r, stage = params
    from casimir_search.em.runtime import CPU

    rt = CPU if cpu else pec_trial.device
    if not cpu:
        pool = rt.xp.get_default_memory_pool()
        pool.free_all_blocks()
    start = perf_counter()
    b, parts, shape = setup(*params, compact=cpu)
    check(b)
    p = np.vstack([x for x, w in parts.values()])
    order = (24, 30 if cpu else 36)[stage]
    cut = (48, 56 if cpu else 68)[stage]
    result = integrate(
        [b],
        p,
        order=order,
        cutoff=cut,
        runtime=rt,
        panels=PanelRule(5, near=1.5),
        probe_degree=5,
        batch=96,
    )
    rt.sync()
    t = result.tensor
    np.testing.assert_allclose(
        t[:, 0, 0], result.electric + result.magnetic, atol=2e-9, rtol=1.0e-9
    )
    i = 0
    data = {"tri": b.triangles}
    for label, (x, w) in parts.items():
        field = t[i : i + len(w)]
        i += len(w)
        data[label] = np.column_stack([x, w, field.reshape(-1, 16)])
        stress_scores(field, w)
        if (
            label not in ("features", "ray")
            and name != "dent"
            and np.min(field[:, 0, 0]) < pec_floor(0.35)
        ):
            raise ArithmeticError("PEC floor failed")
    tmp = root / (key + ".partial")
    with tmp.open("wb") as stream:
        np.savez_compressed(stream, **data)
        stream.flush()
        os.fsync(stream.fileno())
    tmp.replace(root / (key + ".npz"))
    return dict(
        key=key,
        name=name,
        r=r,
        stage=stage,
        nodes=len(b.triangles),
        grid=len(p),
        order=order,
        cut=cut,
        area=area(b),
        device=-1 if cpu else pec_trial.card,
        pool=0 if cpu else pool.total_bytes(),
        seconds=perf_counter() - start,
        **shape,
    )


def resolved_plan():
    # The first 36 coarse records are durable in cellular-01.
    return {
        k: v
        for k, v in plan()
        if not v[0].startswith("disorder")
        and (v[-1] or v[0] in NETWORKS or v[0] == "sealed")
    }


def guarded(root, key, params):
    try:
        return compute(root, key, params)
    except np.linalg.LinAlgError:
        print("Rejected factorization", key, flush=True)
        return {"key": key, "rejected": "factorization", "seconds": 0}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    tasks = resolved_plan()
    if "--check" in sys.argv:
        for k, v in tasks.items():
            b, parts, shape = setup(*v)
            print(k, len(b.triangles), sum(len(w) for x, w in parts.values()))
            check(b)
    else:
        with pec_trial.Devices(root) as lab:
            calibrate(lab)
            todo = {
                k: (root, k, v)
                for k, v in tasks.items()
                if k not in lab.cache or not (root / (k + ".npz")).is_file()
            }
            rows = lab.batch(list(tasks), todo, guarded)
            if set(lab.cache) != set(tasks):
                raise ValueError("Plan mismatch")
            print("complete", len(rows), flush=True)
