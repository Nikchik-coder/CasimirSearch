"""Paired periodic Maxwell jobs under the topology launcher."""

import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial

from casimir_search.em.bloch import coupled
from casimir_search.em.runtime import CPU

DESIGNS = [
    (366, 35, 140.8),
    (500, 50, 225),
    (510, 36, 225),
    (366.3, 34.33, 140.81),
    (415.14, 23.41, 163.5),
]


def tasks():
    cases = {}
    for i, design in enumerate(DESIGNS):
        for name in ("FCC", "BCC", "HCP"):
            rules = [(2, 13, 1.01, 3, 14), (4, 18, 2.1, 4, 20), (5, 21, 2.6, 5, 24)]
            if not i:
                rules.extend(
                    [
                        (4, 18, 1.01, 4, 20),
                        (4, 18, 2.1, 3, 20),
                        (4, 18, 2.1, 6, 20),
                        (4, 18, 3.1, 6, 20),
                        (4, 18, 2.1, 4, 28),
                    ]
                )
                if name != "HCP":
                    rules.extend([(6, 23, 2.6, 5, 24), (7, 25, 3.1, 6, 26)])
            if name == "FCC" and i:
                rules.append((7, 25, 3.1, 6, 26))
            for j, rule in enumerate(rules):
                cases[f"{name}-{i}-{j}"] = (name, *design, 50, *rule)
    return cases


def calibration(runtime=CPU):
    return coupled("FCC", 366, 35, 140.8, 50, 2, 13, 1.5, 3, 2, runtime)[0]


def check(ref):
    z = calibration(pec_trial.device)
    np.testing.assert_allclose(z, ref, rtol=1e-10, atol=1e-13)
    return float(abs(z - ref).max())


def run(key, args):
    device = pec_trial.device
    pool = device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    res, err = coupled(*args, device)
    row = dict(
        zip(
            ["lattice", "nm", "t", "d", "gap", "L", "order", "radius", "q", "cut"],
            args,
            strict=True,
        )
    )
    row.update(
        key=key,
        pair_TE=res[0, 0],
        pair_TM=res[0, 1],
        TE=res[1, 0],
        TM=res[1, 1],
        correction=res[1].sum(),
        reciprocity=err,
        seconds=perf_counter() - start,
        device=pec_trial.card,
        pool=pool.total_bytes(),
    )
    print(key, res[1], err, row["seconds"], row["pool"], flush=True)
    return row


if __name__ == "__main__":
    root = Path(sys.argv[1])
    plan = tasks()
    with pec_trial.Devices(root) as lab:
        ref = calibration()
        checks = [w.submit(check, ref) for w in lab.workers]
        print("CPU vs GPU", [x.result() for x in checks], flush=True)
        todo = {k: (k, v) for k, v in plan.items() if k not in lab.cache}
        rows = lab.batch(list(plan), todo, run)
        print("complete", len(rows), flush=True)
