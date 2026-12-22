"""FP64 multi-conductor rules, pointwise CPU checks and durable GPU batches."""

import hashlib
import json
from dataclasses import asdict, dataclass
from time import perf_counter

import numpy as np
import pec_trial
from pec_trial import Devices, checkpoint

from casimir_search.bdm import direct_linear_flux
from casimir_search.em.integrate import integrate
from casimir_search.em.layouts import Layout, boundaries, certify
from casimir_search.em.maps import Cube
from casimir_search.em.pair import integrate_many
from casimir_search.em.panels import PanelRule
from casimir_search.em.ranking import scores
from casimir_search.em.runtime import CPU


@dataclass(frozen=True)
class Sampling:
    cells: int
    grid: int
    order: int
    mode: str = "graded"
    flip: bool = False
    flux: bool = False
    cutoff: float = 32.0


RULES = {
    "screen": Sampling(32, 6, 16),
    "adaptive": Sampling(40, 8, 24, "adaptive"),
    "fine": Sampling(46, 10, 32),
    "alternate": Sampling(44, 10, 32, "uniform", True),
    "flux": Sampling(28, 10, 32, "graded", True, True),
    "target": Sampling(50, 20, 48, cutoff=48.0),
}


RECHECK = {
    "mesh50": Sampling(50, 10, 32),
    "mesh54": Sampling(54, 10, 32),
    "edge50": Sampling(50, 10, 32, "adaptive"),
    "flux32": Sampling(32, 10, 32, "graded", True, True),
    "freq48": Sampling(50, 10, 48, cutoff=48.0),
}
ALL_RULES = {**RULES, **RECHECK}


def meshes(design, rule):
    # Some body counts round unevenly. Reduce the pitch resolution together
    # until BOTH dense blocks and the chosen independent solver fit.
    for cells in range(rule.cells, 5, -2):
        bodies = boundaries(design, cells, rule.mode, rule.flip)
        sizes = [0, 0]
        for n in sorted((len(b.triangles) for b in bodies), reverse=True):
            sizes[int(sizes[0] > sizes[1])] += n
        if max(sizes) <= 6272 and (not rule.flux or sum(sizes) <= 4096):
            return bodies, dict(cells=cells, **certify(design, bodies))
    raise ValueError("Cannot fit within the dense limits")


def field(design, rule, part, runtime, *, direct=False):
    bodies, info = meshes(design, rule)
    if part is not None:
        bodies = [bodies[part]]
    points = Cube((0, 0, 0), 0.30, rule.grid).points
    kw = {
        "order": rule.order,
        "cutoff": rule.cutoff,
        "runtime": runtime,
        "panels": PanelRule(6, near=1.5),
    }
    if rule.flux:
        tensor = direct_linear_flux(bodies, points, **kw)
    else:
        solve = integrate if direct or len(bodies) == 1 else integrate_many
        values = solve(bodies, points, batch=128, probe_degree=5, **kw)
        np.testing.assert_allclose(
            values.electric + values.magnetic, values.density, atol=2e-13
        )
        tensor = values.tensor
    runtime.sync()
    if tensor.dtype != np.float64 or not np.isfinite(tensor).all():
        raise ValueError("Expected a finite double precision field")
    return tensor, info


def compare(design, rule, reference):
    result, _ = field(design, rule, None, pec_trial.device)
    np.testing.assert_allclose(result, reference, atol=2e-11, rtol=2e-10)
    return float(np.max(np.abs(result - reference)))


def calibration(devices):
    design = Layout("walls", 3, (0.034, 0.9, 2.0, 0.25, 0, 1.8, 0.5, 0.5))
    errors = {}
    for flux in (False, True):
        rule = Sampling(6, 3, 10, flux=flux)
        ref, _ = field(design, rule, None, CPU, direct=True)
        jobs = [w.submit(compare, design, rule, ref) for w in devices.workers]
        errors["flux" if flux else "rwg"] = [j.result() for j in jobs]
    checkpoint(devices.root / "calibration.json", errors)
    print("Pointwise CPU errors", errors, flush=True)


def signature(design, label, part):
    payload = {"layout": asdict(design), "rule": asdict(ALL_RULES[label]), "part": part}
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def solve_one(key, design, label, part):
    pool = pec_trial.device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    tensor, info = field(design, ALL_RULES[label], part, pec_trial.device)
    return dict(
        **info,
        **scores(tensor, 0.3**3),
        key=key,
        average=tensor.mean(0).tolist(),
        seconds=perf_counter() - start,
        pool=pool.total_bytes(),
        device=pec_trial.card,
    )


class Lab(Devices):
    def measure(self, requests):
        order = []
        todo = {}
        for design, label, part in requests:
            key = signature(design, label, part)
            order.append(key)
            if key not in self.cache:
                todo[key] = (key, design, label, part)
        return self.batch(order, todo, solve_one)
