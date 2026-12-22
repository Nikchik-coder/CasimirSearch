"""Finite truncation of the weak ripples and non-axisymmetric PEC controls."""

import sys
from pathlib import Path
from time import perf_counter

import numpy as np
from tunnel_gpu import calibrate, check, pec_trial, run

from casimir_search.em.helical import helical
from casimir_search.em.observables import null_stress
from casimir_search.em.passage import SI
from casimir_search.em.tunnels import D, record


def twist(root, key, scale, turns, q):
    device = pec_trial.device
    pool = device.xp.get_default_memory_pool()
    pool.free_all_blocks()
    start = perf_counter()
    n, order, degree = ((12, 14, 4), (18, 20, 5), (24, 26, 6))[q]
    mesh = helical(scale, turns, n, int(n * (1 + scale / 6)))
    x = np.geomspace(0.04, 100, 54) + scale / 2
    z = np.r_[-x[::-1], np.linspace(-scale / 2, scale / 2, 161), x]
    pts = np.column_stack([0 * z, 0 * z, z])
    field = pec_trial.integrate(
        [mesh],
        pts,
        order=order,
        cutoff=17,
        batch=64,
        runtime=device,
        panels=pec_trial.PanelRule(degree, near=1.5),
        probe_degree=5,
    )
    y = null_stress(field.tensor) * SI * (100 / D) ** 4
    r = record("twist_" + str(turns), scale, q, "PEC", 0, 0, z * D, y)
    device.sync()
    pec_trial.store_field(root, key, np.column_stack([z * D, y]))
    r.update(
        key=key,
        seconds=perf_counter() - start,
        device=pec_trial.card,
        pool=pool.total_bytes(),
        panels=len(mesh.triangles),
    )
    print(
        key, r["local"], r["negative"], r["ratio"], r["seconds"], r["pool"], flush=True
    )
    return r


def campaign(lab):
    jobs = {}
    for q in (2, 3):
        for metal in ("PEC", "Al"):
            for count in (1, 2, 4, 8, 16, 32):
                for eps in (0, 0.0002685791502314169, 0.002, 0.02):
                    p = (f"ripple_{count}_{eps}", count * 3.125, q, metal, 0, True)
                    key = "-".join(map(str, p))
                    if key not in lab.cache:
                        jobs[key] = (lab.root, key, *p)
    lab.batch(list(jobs), jobs, run)
    jobs = {}
    for q in range(3):
        for scale in (4, 8, 16):
            for turns in (None, 0, 1, -1, 2, 4):
                key = f"helix-{scale}-{turns}-{q}"
                if key not in lab.cache:
                    jobs[key] = (lab.root, key, scale, turns, q)
    lab.batch(list(jobs), jobs, twist)
    print("Finished", len(lab.cache), flush=True)


if __name__ == "__main__":
    with pec_trial.Devices(Path(sys.argv[1])) as lab:
        ref = calibrate()
        checks = [w.submit(check, ref) for w in lab.workers]
        print("Calibration", ref, [x.result() for x in checks], flush=True)
        campaign(lab)
