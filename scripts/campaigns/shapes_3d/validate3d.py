"""Re-evaluate the pilot and a sphere control. Saves convergence and profile CSVs."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from search3d import load_design

from casimir_search.field3d import (
    ORDER,
    aligned,
    axis,
    cylinder,
    geometry,
    objective,
    regular,
    sphere_exact,
    sphere_test,
    stress,
    whole_ray,
)


def solo_average(bodies, points, weights, **opts):
    return sum(
        weights @ stress((c[None], A[None]), points, **opts) for c, A in zip(*bodies)
    )


def refine_height(u, v, gpu=False, paired=False):
    layout = aligned if paired else regular
    p, w = cylinder(2, 12 if paired else 9, 5)

    def score(h):
        return objective(
            layout(h, u, v),
            quad=(p, w),
            n=56,
            nf=22,
            eta=0.65 if paired else 0.56,
            gpu=gpu,
        )

    opt = minimize_scalar(
        score, method="bounded", bounds=(0.85, 1.3), options={"xatol": 0.0005}
    )
    if not opt.success:
        raise RuntimeError(opt.message)
    return opt.x


# n, eta, rotation index, frequency nodes, cutoff, nr, nphi, nz, core ray nodes
GRIDS = [
    (32, 0.60, 0, 18, 16, 1, 6, 3, 28),
    (64, 0.60, 0, 24, 16, 2, 9, 5, 40),
    (96, 0.55, 2, 30, 20, 2, 12, 6, 56),
    (144, 0.60, 0, 34, 22, 3, 12, 7, 72),
    (176, 0.52, 1, 38, 24, 3, 14, 7, 84),
]
HEAD = [
    "design",
    "n",
    "eta",
    "rotation",
    "nf",
    "limit",
    "nr",
    "na",
    "nz",
    "nray",
    "sphere_relative_error",
    "volume_minimal",
    "volume_conformal",
    "solo_sum_minimal",
    "solo_sum_conformal",
    "axis_integral_minimal",
    "axis_integral_conformal",
    "center_minimal",
    "center_conformal",
]


def check(label, d, spec, dest, gpu=False, profile=False):
    n, eta, rot, nf, limit, nr, na, nz, nray = spec
    opts = {"n": n, "eta": eta, "rot": rot, "nf": nf, "limit": limit, "gpu": gpu}
    err = sphere_test(**opts) / sphere_exact() - 1
    p, w = cylinder(nr, na, nz)
    q, v = whole_ray(nray)
    z = np.linspace(-4.0, 4.0, 401) if profile else np.array([0.0])
    pts = np.vstack([p, q, axis(z)])
    bodies = geometry(d)
    vals = stress(bodies, pts, **opts, improved=True)
    target = vals[: len(p)]
    ray = vals[len(p) : len(p) + len(q)]
    line = vals[-len(z) :]
    solo = solo_average(bodies, p, w, **opts, improved=True)
    if profile:
        np.savetxt(
            dest / (label + "_axis.csv"),
            np.column_stack([z, line]),
            delimiter=",",
            header="z,minimal,conformal",
            comments="",
        )
        np.savetxt(
            dest / (label + "_volume.csv"),
            np.column_stack([p, w, target]),
            delimiter=",",
            header="x,y,z,weight,minimal,conformal",
            comments="",
        )
    return [label, *spec, err, *(w @ target), *solo, *(v @ ray), *line[len(z) // 2]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--paired", action="store_true", help="Use aligned height-tuned controls"
    )
    parser.add_argument("--gpu", action="store_true")
    parser.add_argument("--out", required=True, type=Path, help="new directory")
    parser.add_argument("--search", type=Path, help="also check winner of a search CSV")
    parser.add_argument("--metric", default="minimal", choices=("minimal", "conformal"))
    parser.add_argument(
        "--levels", type=int, choices=range(1, len(GRIDS) + 1), default=4
    )
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    cases = {}
    for label, u, v in [("spheres", 0.0, 0.0), ("ellipsoids", -0.25, 0.18)]:
        h = refine_height(u, v, args.gpu, args.paired)
        print(label, h, flush=True)
        cases[label] = (aligned if args.paired else regular)(h, u, v)
    if args.search:
        cases["candidate"] = load_design(args.search, args.metric)
    for label, d in cases.items():
        np.savetxt(
            args.out / (label + ".csv"),
            d,
            header=",".join(ORDER),
            comments="",
            delimiter=",",
        )
    with (args.out / "checks.csv").open("x", newline="", buffering=1) as f:
        writer = csv.writer(f)
        writer.writerow(HEAD)
        for i, spec in enumerate(GRIDS[: args.levels]):
            for label, d in cases.items():
                row = check(label, d, spec, args.out, args.gpu, i == args.levels - 1)
                writer.writerow(row)
                print(label, spec[0], np.array(row[10:]), flush=True)


if __name__ == "__main__":
    main()
