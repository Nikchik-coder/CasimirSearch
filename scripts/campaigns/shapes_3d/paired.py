"""Refine the aligned follow-up at fixed shape, and cross-check both controls."""

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from validate3d import HEAD, check

from casimir_search.field3d import aligned, cylinder, geometry, objective
from casimir_search.single_layer import nystrom

if __name__ == "__main__":
    dest = Path("aligned")
    dest.mkdir(exist_ok=False)
    quad = cylinder(2, 12, 5)
    shapes = {}
    with (dest / "heights.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["design", "height", "minimal"])
        for label, u, v in [("ellipsoids", -0.25, 0.18), ("spheres", 0.0, 0.0)]:

            def score(h, u=u, v=v, label=label):
                val = objective(aligned(h, u, v), quad=quad, n=56, nf=22, eta=0.65)
                writer.writerow([label, h, val])
                return val

            h = minimize_scalar(
                score, method="bounded", bounds=(0.85, 1.3), options={"xatol": 0.0005}
            ).x
            d = aligned(h, u, v)
            np.savetxt(
                dest / (label + ".csv"),
                d,
                header="z,angle_offset,radial_log,aspect_log,tilt",
                comments="",
                delimiter=",",
            )
            shapes[label] = d
            print(label, h, flush=True)
    with (dest / "checks.csv").open("x", newline="", buffering=1) as f:
        writer = csv.writer(f)
        writer.writerow(HEAD)
        for n, eta, rot in [(96, 0.65, 0), (144, 0.68, 2), (192, 0.68, 1)]:
            for label, d in shapes.items():
                row = check(
                    label,
                    d,
                    (n, eta, rot, 30, 18.0, 3, 12, 7, 72),
                    dest,
                    profile=n == 192,
                )
                writer.writerow(row)
                print(label, n, np.array(row[10:]), flush=True)
    with (dest / "crosscheck.csv").open("x", newline="", buffering=1) as f:
        writer = csv.writer(f)
        writer.writerow(["design", "n", "step", "volume_minimal", "volume_conformal"])
        for label, d in shapes.items():
            vals = nystrom(geometry(d), *cylinder(2, 12, 5), n=192, step=0.002)
            writer.writerow([label, 192, 0.002, *vals])
            print(label, "cross-check", vals, flush=True)
