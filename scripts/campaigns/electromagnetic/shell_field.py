"""One reproducible shell evaluation. FP64 fields, weighted objectives and checkpoints."""

import hashlib
import json
from dataclasses import asdict, dataclass
from time import perf_counter

import numpy as np
import pec_trial
from pec_trial import checkpoint

from casimir_search.em.integrate import integrate
from casimir_search.em.observables import minimum_null_stress, null_stress
from casimir_search.em.panels import PanelRule
from casimir_search.em.runtime import CPU
from casimir_search.em.shell import Shell, build


@dataclass(frozen=True)
class Level:
    n: int
    grid: int = 4
    order: int = 20
    cutoff: float = 32.0
    panel: int = 5
    flip: bool = False
    grade: float = 0.0
    solver: str = "rwg"
    spectral: bool = False
    bound: bool = False


def probes(side, grid):
    x, w = np.polynomial.legendre.leggauss(grid)
    points = np.stack(
        np.meshgrid(*([x * side / 2] * 3), indexing="ij"), axis=-1
    ).reshape(-1, 3)
    weights = np.prod(np.meshgrid(*([w / 2] * 3), indexing="ij"), axis=0).ravel()
    return np.vstack([points, np.tril(np.ones((4, 3)), k=-1) * side / 2]), np.r_[
        weights, np.zeros(4)
    ]


def evaluate(s, level, rt, spectrum=None):
    # Only the analytic collocation grid can exceed the dense panel limit.
    mesh_n = min(18, level.n) if level.solver == "dual" else level.n
    bodies, info = build(s, mesh_n, level.flip, level.grade)
    if s.target == "cube":
        points, w = probes(s.side, level.grid)
    else:
        from casimir_search.em.targets import sample

        points, w = sample(s, level.grid)
        info["parent_area"] = None
    from casimir_search.em.envelope import Envelope

    bound = Envelope(w, rt) if level.bound else None
    if level.solver in ("dipole", "dual"):
        from casimir_search.em.radial import surface_area
        from casimir_search.em.rounded_family import area
        from casimir_search.em.sources import interior

        # The analytic surface, not the visualization mesh, is collocated.
        info.update(
            area=surface_area(s, 12 if level.n <= 10 else 32)
            if s.modes or s.target != "cube"
            else area(s.k, s.side),
            clearance=0.35,
            chord_clearance=0.35,
            scale=1.0,
            faces=0,
        )
        if info["area"] > 18:
            raise ValueError("Area budget exceeded")
        field = interior(
            s,
            points,
            level.n,
            level.order,
            level.cutoff,
            depth=level.grade or 0.35,
            dual=level.solver == "dual",
            runtime=rt,
            spectrum=spectrum,
            envelope=bound,
        )
        if bound is not None:
            info.update(bound.summary())
        rt.sync()
        return field, info, points, w, []
    if level.solver == "bdm":
        from casimir_search.bdm import direct_linear_flux

        f = direct_linear_flux(
            bodies,
            points,
            order=level.order,
            cutoff=level.cutoff,
            runtime=rt,
            panels=PanelRule(level.panel, near=1.5),
            split=True,
        )
        rt.sync()
        return f, info, points, w, bodies
    if level.solver != "rwg":
        raise ValueError(level.solver)
    field = integrate(
        bodies,
        points,
        order=level.order,
        cutoff=level.cutoff,
        batch=96,
        runtime=rt,
        panels=PanelRule(level.panel, near=1.5),
        probe_degree=5,
        envelope=bound,
    )
    if bound is not None:
        info.update(bound.summary())
    rt.sync()
    return field, info, points, w, bodies


def summarize(t, e, m, w):
    if t.dtype != np.float64 or not np.isfinite(t).all():
        raise ValueError("Invalid tensor")
    np.testing.assert_allclose(t[:, 0, 0], e + m, atol=2e-10, rtol=1e-10)
    avg = np.einsum("i,ijk->jk", w, t)
    np.testing.assert_allclose(avg[0, 0], np.trace(avg[1:, 1:]), atol=2e-10)
    u = t[:, 0, 0]
    return dict(
        mean=float(w @ u),
        electric=float(w @ e),
        magnetic=float(w @ m),
        sd=float(np.sqrt(w @ (u - avg[0, 0]) ** 2)),
        low=float(u[:-4].min()),
        high=float(u[:-4].max()),
        negative=float(w @ (u < 0)),
        min_mean_null=float(minimum_null_stress(avg)),
        axial=float(null_stress(avg)),
        center=float(u[-4]),
        face=float(u[-3]),
        edge=float(u[-2]),
        corner=float(u[-1]),
        **{f"T{i}{j}": float(avg[i, j]) for i in range(4) for j in range(i, 4)},
    )


def key_for(s, level):
    return hashlib.sha256(
        json.dumps([asdict(s), asdict(level)], sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def compute(root, key, s, level):
    rt = pec_trial.device
    pool = rt.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    samples = [] if level.spectral else None
    f, info, p, w, bodies = evaluate(s, level, rt, samples)
    spectrum = np.array(
        [[k, weight, float(w @ e), float(w @ m)] for k, weight, e, m in samples or []]
    )
    if level.spectral:
        np.testing.assert_allclose(
            spectrum[:, 2:].sum(0), [w @ f.electric, w @ f.magnetic], atol=1e-12
        )
    values = summarize(f.tensor, f.electric, f.magnetic, w)
    if level.bound:
        np.testing.assert_allclose(values["mean"], info["envelope_trace"], atol=2e-10)
    temp = root / (key + ".tmp")
    with temp.open("wb") as stream:
        np.savez(
            stream,
            p=p,
            spectrum=spectrum,
            w=w,
            t=f.tensor,
            e=f.electric,
            m=f.magnetic,
            triangles=np.concatenate([b.triangles for b in bodies])
            if bodies
            else np.empty((0, 3, 3)),
        )
    temp.replace(root / (key + ".npz"))
    return dict(
        key=key,
        device=pec_trial.card,
        seconds=perf_counter() - start,
        pool=pool.total_bytes(),
        unknowns=f.edges,
        **info,
        **values,
    )


def compare(s, level, ref):
    f = evaluate(s, level, pec_trial.device)[0]
    arr = np.column_stack([f.tensor.reshape(-1, 16), f.electric, f.magnetic])
    np.testing.assert_allclose(arr, ref, rtol=2e-10, atol=2e-10)
    return float(np.max(abs(arr - ref)))


def calibrate(lab, methods=("rwg",)):
    checks = {}
    for method in methods:
        s = Shell(0.15)
        level = Level(4, 2, 8, 24.0, 4, solver=method)
        f = evaluate(s, level, CPU)[0]
        ref = np.column_stack([f.tensor.reshape(-1, 16), f.electric, f.magnetic])
        jobs = [q.submit(compare, s, level, ref) for q in lab.workers]
        checks[method] = [j.result() for j in jobs]
    checkpoint(lab.root / "calibration.json", checks)
    print("Pointwise errors", checks, flush=True)


class Series:
    def __init__(self, lab):
        self.lab = lab
        self.study = {"inputs": {}, "rules": {}, "records": []}

    def save(self, stage):
        checkpoint(self.lab.root / "study.json", dict(stage=stage, **self.study))

    def run(self, label, level, cases):
        for name, s in cases.items():
            if self.study["inputs"].setdefault(name, asdict(s)) != asdict(s):
                raise ValueError(name)
        if self.study["rules"].setdefault(label, asdict(level)) != asdict(level):
            raise ValueError(label)
        keys = [key_for(s, level) for s in cases.values()]
        todo = {
            k: (self.lab.root, k, s, level)
            for k, s in zip(keys, cases.values(), strict=True)
            if k not in self.lab.cache
        }
        rows = self.lab.batch(keys, todo, compute)
        for name, row in zip(cases, rows, strict=True):
            self.study["records"].append(dict(name=name, level=label, **row))
        self.save(label)
        print(
            label,
            [
                (k, round(r["mean"], 7), round(r["scale"], 5), round(r["seconds"], 2))
                for k, r in zip(cases, rows, strict=True)
            ],
            flush=True,
        )
        return {name: r["mean"] for name, r in zip(cases, rows, strict=True)}
