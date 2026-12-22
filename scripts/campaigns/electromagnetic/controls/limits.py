"""Centered-ball magnetic comparison and an equal-volume spherical-target check."""

import csv
import sys

import numpy as np
from sphere_reference import density_coeff, rule


def center(n):
    x, w = rule(n, 0.0, 60.0)
    e = np.exp(-2 * x)
    factor = w * x**3 * e / (2 * np.pi**2)
    magnetic = -sum(factor / ((x - 1) / (x + 1) + e))
    electric = sum(factor / ((x * x - x + 1) / (x * x + x + 1) - e))
    return electric, magnetic


def comparison(n):
    e, m = center(n)
    t = 0.3 * np.cbrt(3 / (4 * np.pi))
    a = t + 0.35
    x, w = rule(n // 4, 0.0, 1.0)
    avg = (
        sum(
            3 * u * u * v * density_coeff(u * t / a, 20, n, 60.0)
            for u, v in zip(x, w, strict=True)
        )
        / a**4
    )
    if abs(e + m - density_coeff(0.0)) > 1.0e-7:
        raise ValueError("Center normalization mismatch")
    return [n, e, m, e + m, m / 0.35**4, t, a, avg]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "order",
            "sphere_center_E",
            "sphere_center_B",
            "sphere_center_U",
            "ball_lower",
            "target_radius",
            "cavity_radius",
            "ball_mean",
        ]
    )
    for order in (80, 112, 160):
        writer.writerow(comparison(order))
