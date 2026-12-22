"""Same- and cross-frequency comparison at the cube benchmark."""

import os
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from shell_field import probes

from casimir_search.em.integrate import integrate
from casimir_search.em.multiplier import Comparison
from casimir_search.em.panels import PanelRule
from casimir_search.em.runtime import CPU
from casimir_search.em.shell import Shell, build
from casimir_search.em.sources import interior


def calculate(params, rt):
    backend, n, grid, order, cut = params
    p, w = probes(0.30, grid)
    p, w = p[:-4], w[:-4]
    check = Comparison(p, w, 0.30, rt)
    s = Shell(0.15)
    if backend == "dual":
        f = interior(s, p, n, order, cut, 0.38, dual=True, runtime=rt, envelope=check)
    else:
        f = integrate(
            build(s, n)[0],
            p,
            order=order,
            cutoff=cut,
            batch=96,
            runtime=rt,
            panels=PanelRule(6, near=1.5),
            probe_degree=5,
            envelope=check,
        )
    rt.sync()
    rows = np.array(check.rows)
    np.testing.assert_allclose(
        rows[:, 2:4].sum(0), [w @ f.electric, w @ f.magnetic], atol=2e-10
    )
    return rows, check.names


def calibrate(ref):
    obs = calculate(("dual", 5, 2, 8, 24), pec_trial.device)[0]
    np.testing.assert_allclose(obs, ref, atol=1e-8, rtol=2e-10)
    return float(np.max(abs(obs - ref)))


def compute(root, key, params):
    rt = pec_trial.device
    pool = rt.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    rows, names = calculate(params, rt)
    tmp = root / (key + ".tmp")
    with tmp.open("w") as stream:
        np.savetxt(stream, rows, delimiter=",", header=",".join(names), comments="")
        stream.flush()
        os.fsync(stream.fileno())
    tmp.replace(root / (key + ".csv"))
    values = dict(zip(names[2:], rows.sum(0)[2:].tolist(), strict=True))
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
    for g, o, cut, n, m in [
        (3, 20, 32, 12, 12),
        (4, 30, 40, 18, 16),
        (5, 36, 46, 22, 18),
        (6, 40, 48, 22, 18),
    ]:
        yield f"dual-{g}", ("dual", n, g, o, cut)
        yield f"mesh-{g}", ("mesh", m, g, o, cut)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with pec_trial.Devices(root) as lab:
        ref = calculate(("dual", 5, 2, 8, 24), CPU)[0]
        trials = [w.submit(calibrate, ref) for w in lab.workers]
        print("Pointwise errors", [t.result() for t in trials], flush=True)
        tasks = dict(plan())
        todo = {
            k: (root, k, v)
            for k, v in tasks.items()
            if k not in lab.cache or not (root / (k + ".csv")).is_file()
        }
        results = lab.batch(list(tasks), todo, compute)
        print("complete", len(results), flush=True)
