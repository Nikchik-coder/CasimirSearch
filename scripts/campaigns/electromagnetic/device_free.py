"""Final adaptive 50 nm support-constrained isolated FCC screen."""

import sys
from functools import partial
from itertools import product
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial

from casimir_search.em.cell_check import Collocation
from casimir_search.em.cell_modes import means, spectrum
from casimir_search.em.device_geometry import free, support
from casimir_search.em.runtime import CPU

# Angular cutoff, quadrature or collocation points, thermal nodes and cutoff
RULES = [
    (7, 15, 20, 42),
    (10, 22, 25, 48),
    (13, 28, 34, 52),
    (8, 182, 21, 42),
    (11, 315, 27, 48),
    (14, 427, 34, 52),
]
DIAMS = np.arange(116.0, 178.01, 1.0)


def solve(D, t, a, b, q, runtime):
    L, n, N, cut = RULES[q]
    f = partial(free, a=a, b=b, c=0.0)
    basis = Collocation(a, b, L, n, runtime) if q >= 3 else None
    data = spectrum(f, D, t, L, n, N, cut, runtime, basis=basis)
    mean = means(D, DIAMS / 2, data)
    factor = support(a, b)
    pitch = factor * (D + 2 * t) + 50
    # More distant FCC contacts start at sqrt(2)*pitch.
    assert np.sqrt(2) * pitch > (1 + 0.4 * a + 0.75 * b) * (D + 2 * t) + 50
    signed = mean * np.sqrt(2) * np.pi / 6 * (DIAMS / pitch) ** 3 * 1e3
    mass = 2700 * np.sqrt(2) * data[-1] * ((D + 2 * t) ** 3 - D**3) / pitch**3
    i = int(signed.argmin())
    if not np.isfinite(signed).all():
        raise ArithmeticError("Invalid trial")
    return {
        "nm": D,
        "t": t,
        "a": a,
        "b": b,
        "q": q,
        "method": "QR" if q >= 3 else "Galerkin",
        "factor": factor,
        "pitch": pitch,
        "volume": data[-1],
        "kg_m3": mass,
        "target": DIAMS[i],
        "mean": mean[i],
        "signed": signed[i],
        "specific": -signed[i] * 1000 / mass,
        "at140": signed[24],
        "at141": signed[25],
    }


def calibrate(runtime=CPU):
    return np.array(
        [solve(366, 35, 0.035, 0.025, q, runtime)["signed"] for q in (0, 3)]
    )


def check(ref):
    a = calibrate(pec_trial.device)
    np.testing.assert_allclose(a, ref, rtol=1e-8, atol=1e-9)
    return abs(a - ref).max().item()


def run(key, args):
    device = pec_trial.device
    pool = device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    row = solve(*args, device)
    device.sync()
    row.update(
        key=key,
        seconds=perf_counter() - start,
        device=pec_trial.card,
        pool=pool.total_bytes(),
    )
    print(key, args, row["signed"], row["seconds"], row["pool"], flush=True)
    return row


def campaign(lab):
    def stage(params):
        jobs = {"-".join(map(str, p)): p for p in params}
        todo = {k: (k, p) for k, p in jobs.items() if k not in lab.cache}
        out = lab.batch(list(jobs), todo, run)
        return sorted(out, key=lambda r: r["signed"])

    grid = stage(
        (366, 35, a, b, 0)
        for a, b in product(
            [0.0, 0.03, 0.06, 0.09, 0.12, 0.15, 0.18],
            [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12],
        )
    )
    elite = stage((366, 35, v["a"], v["b"], 1) for v in grid[:12])
    a, b = elite[0]["a"], elite[0]["b"]
    local = stage(
        (366, 35, round(a + x, 4), round(b + y, 4), 1)
        for x, y in product(
            [-0.02, -0.01, 0.0, 0.01, 0.02], [-0.015, -0.0075, 0.0, 0.0075, 0.015]
        )
        if 0 <= a + x <= 0.18 and 0 <= b + y <= 0.13
    )
    a, b = local[0]["a"], local[0]["b"]
    scan = stage(
        (D, t, a, b, 1)
        for D, t in product([345, 355, 366, 375, 385, 395], [31, 33, 34, 35, 36, 38])
    )
    finalists = [(366, 35, 0.0, 0.0), (366, 35, a, b)] + [
        (r["nm"], r["t"], a, b) for r in scan[:3]
    ]
    stage((*p, q) for p, q in product(finalists, [0, 1, 2, 3, 4, 5]))
    print("Finished", len(lab.cache), flush=True)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    with pec_trial.Devices(root) as lab:
        ref = calibrate()
        checks = [w.submit(check, ref) for w in lab.workers]
        print("Calibration", ref, [x.result() for x in checks], flush=True)
        campaign(lab)
