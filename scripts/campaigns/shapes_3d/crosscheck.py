"""Check saved geometries with the single-layer solver."""

import argparse
import csv
from pathlib import Path

import numpy as np

from casimir_search.field3d import cylinder, geometry, sphere_exact
from casimir_search.single_layer import nystrom


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--n", type=int, nargs="+", default=[96, 160, 256])
    args = parser.parse_args()
    p, w = cylinder(2, 9, 5)
    with args.out.open("x", newline="", buffering=1) as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "design",
                "n",
                "step",
                "volume_minimal",
                "volume_conformal",
                "sphere_relative_error",
            ]
        )
        for n in args.n:
            step = 0.004 * 96 / n
            ball = (np.array([[0.0, 0.0, 1.34]]), np.eye(3)[None] * 0.34)
            err = (
                nystrom(ball, np.zeros((1, 3)), np.ones(1), n=n, step=step)[0]
                / sphere_exact()
                - 1
            )
            for label in ("spheres", "ellipsoids", "candidate"):
                file = args.folder / (label + ".csv")
                if not file.exists():
                    continue
                d = np.loadtxt(file, skiprows=1, delimiter=",")
                vals = nystrom(geometry(d), p, w, n=n, step=step)
                writer.writerow([label, n, step, *vals, err])
                print(label, n, vals, err, flush=True)


if __name__ == "__main__":
    main()
