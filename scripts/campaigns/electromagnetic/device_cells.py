"""Paired H100 study of general cells and refined lattice shifts."""

import sys
from pathlib import Path
from time import perf_counter

import device_lattice
import numpy as np
import pec_trial
from scipy.stats import qmc

from casimir_search.em.cell_modes import means, spectrum
from casimir_search.em.chamber import at, field
from casimir_search.em.device_geometry import geometry
from casimir_search.em.runtime import CPU

RULES = [(5, 12, 17, 40), (8, 18, 24, 46), (11, 24, 30, 50)]


def designs():
    yield "sphere", ()
    for name in ("cube", "hex-prism", "rhombic-dodecahedron", "truncated-octahedron"):
        for p in (0, 8, 4):
            yield name, (p,)
    for name in ("wp0", "wp2"):
        yield name, ()
    for point in qmc.Sobol(3, scramble=True, seed=550).random_base2(5):
        yield "free", tuple((point - 0.5) * [0.42, 0.22, 0.16])


def plan():
    for q in range(3):
        for i, (name, params) in enumerate(designs()):
            for D in (300, 366, 450, 560) if i < 15 and q < 2 else (366,):
                yield f"shape-{i}-{D}-{q}", (name, params, D, 35, q)


def lattice():
    for i, design in enumerate(device_lattice.DESIGNS):
        rules = [(5, 21, 2.6, 5, 24), (7, 25, 3.1, 6, 26)]
        if i in (0, 3):
            rules.extend([(7, 25, 4.1, 7, 26), (8, 27, 4.1, 7, 26)])
        for name in ("FCC", "BCC", "HCP"):
            for j, rule in enumerate(rules if name == "FCC" else rules[:2]):
                if name == "HCP" and rule[0] >= 7:
                    rule = (6, 23, 3.1, 6, 26)
                yield f"high-{name}-{i}-{j}", (name, *design, 50, *rule)
    for D in (350, 360, 366, 370, 380):
        for t in (31, 32, 33, 34, 35, 36, 37):
            for j, rule in enumerate([(3, 15, 2.1, 4, 18), (5, 21, 2.6, 5, 24)]):
                yield f"tune-{D}-{t}-{j}", ("FCC", D, t, 140.8, 50, *rule)


def calibration(runtime=CPU):
    s = spectrum(geometry("sphere", ())[0], 500, 50, 4, 9, 13, 38, runtime)
    return means(500, [50, 70], s)


def check(ref):
    z = calibration(pec_trial.device)
    np.testing.assert_allclose(z, ref, rtol=1e-10, atol=1e-12)
    return float(abs(z - ref).max())


def run(key, args):
    device = pec_trial.device
    xp = device.xp
    pool = xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    name, params, D, t, q = args
    f, V = geometry(name, params)
    data = spectrum(f, D, t, *RULES[q], device)
    sizes = np.arange(80, 202, 4)
    values = means(D, sizes / 2, data)
    device.sync()
    if not np.isfinite(values).all():
        raise ArithmeticError("Check traces")
    row = {
        "key": key,
        "name": name,
        "params": params,
        "nm": D,
        "t": t,
        "q": q,
        "volume": data[-1],
        "V": V,
        "means": values.tolist(),
        "device": pec_trial.card,
        "pool": pool.total_bytes(),
        "seconds": perf_counter() - start,
    }
    print(key, name, values[15], row["seconds"], row["pool"], flush=True)
    return row


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with pec_trial.Devices(root) as lab:
        device_lattice_ref = device_lattice.calibration()
        checks = [
            w.submit(device_lattice.check, device_lattice_ref) for w in lab.workers
        ]
        print("Bloch errors", [c.result() for c in checks], flush=True)
        a = calibration()
        exact = 3 * at(field(500, 50, 300, 30, 64)[3], np.array([0.2, 0.28]))
        np.testing.assert_allclose(a, exact, rtol=0.01)
        checks = [w.submit(check, a) for w in lab.workers]
        print("Cell errors", [c.result() for c in checks], a, exact, flush=True)
        for jobs, func in [(dict(lattice()), device_lattice.run), (dict(plan()), run)]:
            todo = {k: (k, p) for k, p in jobs.items() if k not in lab.cache}
            rows = lab.batch(list(jobs), todo, func)
            print("done", len(rows), flush=True)
