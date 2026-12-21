"""Refine the aligned follow-up at fixed shape, and cross-check both controls."""

import csv
from pathlib import Path

import numpy as np

from casimir_search.field3d import aligned, cylinder, geometry
from casimir_search.single_layer import nystrom
from casimir_search.tables import write_validation
from casimir_search.validation import HEAD, refine_height, validate

if __name__ == "__main__":
    dest = Path("aligned")
    dest.mkdir(exist_ok=False)
    shapes = {}
    with (dest / "heights.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["design", "height", "minimal"])
        for label, u, v in [("ellipsoids", -0.25, 0.18), ("spheres", 0.0, 0.0)]:
            h = refine_height(
                u,
                v,
                paired=True,
                observe=lambda height, value, label=label: writer.writerow(
                    [label, height, value]
                ),
            )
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
                result = validate(
                    label,
                    d,
                    (n, eta, rot, 30, 18.0, 3, 12, 7, 72),
                    profile=n == 192,
                )
                write_validation(writer, dest, result)
                print(label, n, np.array(result.row[10:]), flush=True)
    with (dest / "crosscheck.csv").open("x", newline="", buffering=1) as f:
        writer = csv.writer(f)
        writer.writerow(["design", "n", "step", "volume_minimal", "volume_conformal"])
        for label, d in shapes.items():
            vals = nystrom(geometry(d), *cylinder(2, 12, 5), n=192, step=0.002)
            writer.writerow([label, 192, 0.002, *vals])
            print(label, "cross-check", vals, flush=True)
