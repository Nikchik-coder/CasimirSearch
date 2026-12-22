"""Bounded FP64 runner for fixed-layout subsets and enclosure controls."""

import hashlib
import json
from dataclasses import asdict, replace
from time import perf_counter

import numpy as np
import pec_trial
from topology_field import Sampling

from casimir_search.em.counts import build
from casimir_search.em.enclosure import audit, channel, reverse_diagonals
from casimir_search.em.maps import Cube
from casimir_search.em.pair import integrate_many
from casimir_search.em.panels import PanelRule
from casimir_search.em.ranking import scores
from casimir_search.em.walls import surfaces


def mesh(case, rule, mask):
    if not 0 < mask < 1 << case.count:
        raise ValueError("Invalid subset")
    for cells in range(rule.cells, 5, -2):
        axes = ()
        if case.family == "channel":
            bodies = list(channel(case, cells, rule.mode == "adaptive"))
        elif case.family == "walls":
            bodies = list(surfaces(case, cells, rule.mode == "adaptive"))
        else:
            bodies, axes = build(case, cells)
            if rule.flip:
                raise ValueError("Alternate diagonals require rectangular patches")
        if rule.flip:
            bodies = reverse_diagonals(bodies)
        loads = [0, 0]
        for n in sorted([len(b.triangles) for b in bodies], reverse=True):
            loads[int(loads[0] > loads[1])] += n
        if max(loads) <= 6272:
            break
    else:
        raise ValueError("Oversized mesh")
    audit(case, bodies, axes)
    selected = [b for i, b in enumerate(bodies) if mask & (1 << i)]
    info = audit(replace(case, count=len(selected)), selected, axes, full=False)
    return selected, dict(cells=cells, **info)


def key_for(case, rule, mask):
    raw = json.dumps(
        [asdict(case), asdict(rule), mask], sort_keys=True, allow_nan=False
    )
    return hashlib.sha256(raw.encode()).hexdigest()


def solve(key, case, rule, mask):
    device = pec_trial.device
    pool = device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    bodies, info = mesh(case, rule, mask)
    points = Cube((0, 0, 0), case.side, rule.grid).points
    result = integrate_many(
        bodies,
        points,
        order=rule.order,
        cutoff=rule.cutoff,
        batch=128,
        runtime=device,
        panels=PanelRule(6, near=1.5),
        probe_degree=5,
    )
    device.sync()
    tensor = result.tensor
    if tensor.dtype != np.float64:
        raise ValueError("Require FP64")
    np.testing.assert_allclose(
        result.density, result.electric + result.magnetic, atol=2e-13
    )
    return dict(
        **info,
        **scores(tensor, case.side**3),
        key=key,
        average=tensor.mean(0).tolist(),
        sd=float(result.density.std()),
        low=float(result.density.min()),
        high=float(result.density.max()),
        seconds=perf_counter() - start,
        pool=pool.total_bytes(),
        device=pec_trial.card,
    )


class Lab(pec_trial.Devices):
    def measure(self, requests):
        order = []
        todo = {}
        for case, rule, mask in requests:
            key = key_for(case, rule, mask)
            order.append(key)
            if key not in self.cache:
                todo[key] = (key, case, rule, mask)
        return self.batch(order, todo, solve)


class Study:
    def __init__(self, lab):
        self.lab = lab
        self.rows = []
        self.designs = {}
        self.rules = {}

    def run(self, level, rule, designs):
        if self.rules.setdefault(level, asdict(rule)) != asdict(rule):
            raise ValueError("Changed rule")
        tasks = []
        for name, (case, mask) in designs.items():
            if self.designs.setdefault(name, asdict(case)) != asdict(case):
                raise ValueError("Changed geometry")
            tasks.append((case, rule, mask))
        results = self.lab.measure(tasks)
        for name, (_, _, mask), r in zip(designs, tasks, results, strict=True):
            self.rows.append(dict(name=name, level=level, mask=mask, **r))
        self.save(level)
        return dict(zip(designs, results, strict=True))

    def save(self, stage="complete"):
        pec_trial.checkpoint(
            self.lab.root / "study.json",
            {
                "stage": stage,
                "designs": self.designs,
                "rules": self.rules,
                "records": self.rows,
            },
        )
        print("Checkpoint", stage, len(self.rows), flush=True)


def entire(designs):
    return {k: (case, (1 << case.count) - 1) for k, case in designs.items()}


def rule(cells, grid=8, order=24, **kw):
    return Sampling(cells, grid, order, **kw)
