"""Pressure and density distribution in the target and the surrounding annulus."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from transition import C, D

from casimir_search.em.accessible import measure, survival
from casimir_search.em.interiors import spherical, unit_rule


def evaluate(task):
    h, a, delta, q = task
    R = D + h
    cut = 0 if delta == 0 else delta
    lo, hi = (C, D) if delta == 0 else ((a + cut if a else 0), R - cut)
    x, w = unit_rule((28, 52)[q])
    r = lo + (hi - lo) * x
    wt = 4 * np.pi * r * r * w * (hi - lo)
    z = spherical(R, r, q, a)
    u, pr, pt = z[:3].sum(0) if a else z[0]
    energy = measure(u, wt)
    radial = measure(u + pr, wt)
    transverse = measure(u + pt, wt)
    mu, b = unit_rule(64)
    direction = (u + pt)[:, None] + (pr - pt)[:, None] * mu**2
    fixed = measure(direction.ravel(), np.outer(wt, b).ravel())
    levels = (0, 0.25, 0.5, 0.75, 1, 2, 10, 100, 1000)
    record = dict(
        h=h,
        a=a,
        delta=delta,
        q=q,
        **energy,
        radial_mean=radial["mean"],
        tangent_mean=transverse["mean"],
        z_mean=fixed["mean"],
        z_volume=fixed["occupied"],
        z_negative=fixed["negative"],
        ray=(hi - lo) * (w @ (u + pr)),
        Nradial=radial["occupied"],
        Ntangent=transverse["occupied"],
        pmin=np.minimum(pt, pr).min(),
        pmax=np.maximum(pt, pr).max(),
    )
    record.update({f"V{t}": v for t, v in zip(levels, survival(u, wt, levels))})
    np.testing.assert_allclose(pr + 2 * pt, u, rtol=1.0e-8, atol=1.0e-8)
    return record, np.column_stack([r, wt, u, pr, pt])


if __name__ == "__main__":
    root = Path(sys.argv[1])
    tasks = [
        (h, a, d, q)
        for h, radii in [
            (0.35, [0, 0.4]),
            (0.25, [0, 0.323312419, 0.5]),
            (0.2, [0, 0.4902280898, 0.55]),
            (0.15, [0, 0.593362071, 0.6]),
            (0.1, [0, 0.65]),
        ]
        for a in radii
        for d in (0, 0.05, 0.025)
        for q in range(2)
    ]
    profiles = {}
    with ProcessPoolExecutor(8) as pool, (root / "profiles.csv").open("x") as stream:
        for i, (r, data) in enumerate(pool.map(evaluate, tasks)):
            if not i:
                writer = csv.DictWriter(stream, fieldnames=r, lineterminator="\n")
                writer.writeheader()
            writer.writerow(r)
            if r["q"] == 1:
                profiles[f"{r['h']}-{r['a']}-{r['delta']}"] = data
    print(len(tasks))
    np.savez_compressed(root / "profiles.npz", **profiles)
