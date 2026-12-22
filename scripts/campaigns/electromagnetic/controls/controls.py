"""Recompute the ideal closed PEC controls for centered target cubes.
Run with Python, NumPy and SciPy. All lengths are in the same L.
These settings are tested only for b=0.30..0.90 and h=0.35.
"""

import csv
from math import pi, sqrt

from cube_reference import check, mean
from scipy.optimize import brentq
from sphere_reference import center_independent, cube_average, density_coeff


def controls(b, h=0.35, order=0):
    a = h + sqrt(3) * b / 2
    d = b + 2 * h
    spec = [(6, 20, 104, 54.0), (8, 28, 144, 72.0), (10, 36, 184, 90.0)][order]
    n, l, nx, xmax = spec
    sph = cube_average(a, b, *spec)
    cub, restricted = mean(d, b, n + 2, n)
    return {
        "target_side": b,
        "clearance": h,
        "radius": a,
        "box_side": d,
        "area_sphere": 4 * pi * a * a,
        "area_box": 6 * d * d,
        "sphere_U": sph,
        "box_U": cub,
        "ratio_abs_sphere_to_box": sph / cub,
        "sphere_center": density_coeff(0) / a**4,
        "box_center": mean(d, 0.0, n + 2, n)[0],
        "box_eq4_9_separate_convention": restricted,
        "octant_order": n,
        "ell_max": l,
        "frequency_order": nx,
        "frequency_max": xmax,
        "box_quadrature": n + 2,
        "box_image_cut": n,
    }


if __name__ == "__main__":
    check()
    prev = None
    assert abs(center_independent() - density_coeff(0)) < 1e-8
    for b in [0.30, 0.45, 0.60, 0.90]:
        for o in range(3):
            r = controls(b, 0.35, o)
            if b == 0.30 and o == 0:
                import sys

                log = csv.DictWriter(
                    sys.stdout, fieldnames=r.keys(), lineterminator="\n"
                )
                log.writeheader()
            log.writerow(r)
            if o == 2:
                for key in ["sphere_U", "box_U"]:
                    assert abs(r[key] - prev[key]) < 1e-7, (b, key, r[key], prev[key])
            prev = r

    def difference(b):
        row = controls(b, order=0)
        return row["sphere_U"] - row["box_U"]

    b = brentq(difference, 0.30, 0.45, xtol=1.0e-9)
    c = controls(b, order=1)
    assert abs(c["sphere_U"] - c["box_U"]) < 1e-8
    print(
        "Equal-magnitude crossing in [0.30, 0.45] for h=0.35:",
        b,
        "b/h:",
        b / 0.35,
        "U:",
        c["box_U"],
        file=sys.stderr,
    )
    with open("radial.csv", "w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["radius", "sphere_U"])
        a = 0.35 + sqrt(3) * 0.15
        for r in (0.0, 0.15, 0.15 * sqrt(2), 0.15 * sqrt(3)):
            writer.writerow([r, density_coeff(r / a, 36, 184, 90.0) / a**4])
