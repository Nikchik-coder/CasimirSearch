"""Re-evaluate the best thermal radii for physical stresses and gap loads."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from clearance import V
from scipy.constants import c, hbar
from transition import C, D

from casimir_search.em.accessible import measure, physical
from casimir_search.em.interiors import unit_rule
from casimir_search.em.radial_medium import medium


def evaluate(task):
    (nm, model, T), row, q = task
    a = float(row["a"])
    R = D + 0.2
    length = nm * 1e-9
    bath = float(row["bath"])
    modes, order, cut = (84, 112, 90) if q == 0 else (120, 164, 124)
    x, w = unit_rule(6 + q * 4)
    r = C + x * (D - C)
    wt = 4 * np.pi * r * r * w * (D - C)
    args = (length, model, modes, order, cut)
    U, Pr, Pt = medium(a, R, r, *args, temperature=T)[1]
    u = U + bath
    pr = Pr + bath / 3
    pt = Pt + bath / 3
    m = measure(u, wt)
    np.testing.assert_allclose(m["mean"], float(row["total"]), atol=2e-7, rtol=1.0e-8)
    inward, outer = (
        medium(a, R, [a, R], *args, temperature=T, interface_changes=True)
        if a
        else (0.0, 0.0)
    )
    factor = hbar * c / length**4
    return dict(
        nm=nm,
        T=T,
        model=model,
        q=q,
        a=a,
        inner_nm=a * nm,
        outer_nm=R * nm,
        target_nm=(D - C) * nm,
        mean=m["mean"],
        **physical(m["mean"], m["negative"], length),
        signed_J=m["signed"] * hbar * c / length,
        radial_Pa=factor * (wt @ pr) / V,
        tangent_Pa=factor * (wt @ pt) / V,
        radial_null=(wt @ (u + pr)) / V,
        tangent_null=(wt @ (u + pt)) / V,
        ray=(D - C) * (w @ (u + pr)),
        change_inner_Pa=inward * factor,
        change_outer_Pa=outer * factor,
        inner_traction_N=-inward * factor * 4 * np.pi * (a * length) ** 2,
        outer_traction_N=outer * factor * 4 * np.pi * (R * length) ** 2,
    )


def jobs():
    with Path("results/electromagnetic/clearance-01/thermal.csv").open() as stream:
        best = {}
        for r in csv.DictReader(stream):
            if r["q"] == "1":
                key = int(r["nm"]), r["model"], int(r["T"])
                if key not in best or float(r["total"]) < float(best[key]["total"]):
                    best[key] = r
    for k, v in best.items():
        for q in range(2):
            yield k, v, q


if __name__ == "__main__":
    with (
        ProcessPoolExecutor(6) as pool,
        (Path(sys.argv[1]) / "physical.csv").open("x") as stream,
    ):
        for i, row in enumerate(pool.map(evaluate, jobs())):
            if not i:
                writer = csv.DictWriter(stream, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            if i % 20 == 0:
                print(i, flush=True)
