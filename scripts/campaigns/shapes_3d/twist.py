"""Rotate the upper triplet while leaving heights and radial clearance fixed."""

import csv

import numpy as np

from casimir_search.field3d import cylinder, geometry, stress


def rotate_upper(d, degrees):
    c, A = geometry(d)
    top = c[:, 2] > 0
    assert np.min(np.abs(c[:, 2])) > 0.6
    a = np.deg2rad(60 - degrees)
    R = np.array(
        [[np.cos(a), np.sin(a), 0.0], [-np.sin(a), np.cos(a), 0.0], [0.0, 0.0, 1.0]]
    )
    c[top] = c[top] @ R
    A[top] = A[top] @ R
    return c, A


if __name__ == "__main__":
    with open("twist.csv", "x", newline="", buffering=1) as f:
        wr = csv.writer(f)
        wr.writerow(["shape", "deg", "n", "minimal", "conformal"])
        for label in ("ellipsoids", "spheres"):
            d = np.loadtxt("verified/" + label + ".csv", delimiter=",", skiprows=1)
            for n, angles in [(56, range(0, 61, 5)), (112, [0, 30, 60])]:
                pts, w = cylinder(2, 12, 5)
                for angle in angles:
                    # Rotate a fixed body together with its own collocation mesh.
                    val = w @ stress(
                        rotate_upper(d, angle), pts, n=n, nf=20, eta=0.65, improved=True
                    )
                    wr.writerow([label, angle, n, *val])
                    print(label, angle, n, val, flush=True)
