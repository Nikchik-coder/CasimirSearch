"""Small-amplitude periodic reference, Emig et al. (cond-mat/0211193), Eqs. 46 and 50."""

import numpy as np
from numpy import pi


def cross_amplitude(x, order=1024):
    """J_TM + J_TE, using the two closed forms with the Lerch series summed directly."""
    if not np.isfinite(x) or x < 0.005 or order < 32:
        raise ValueError(
            "The exponential series requires H/period >= .005 and enough terms"
        )
    n = np.arange(order)
    u = np.exp(-4 * pi * x)

    def phi(s):
        return np.sum(u**n / (n + 0.5) ** s)

    common = pi**2 / 120 * (16 * x**4 - 1) * np.arctanh(np.sqrt(u))
    tm = common + np.sqrt(u) * (
        pi / 12 * (x**3 - 1 / (80 * x)) * phi(2)
        + x * x / 12 * phi(3)
        + x / (16 * pi) * phi(4)
        + 1 / (32 * pi**2) * phi(5)
        + 1 / (128 * pi**3 * x) * phi(6)
    )
    te = common + np.sqrt(u) * (
        -pi / 12 * (x**3 + x / 2 + 1 / (80 * x)) * phi(2)
        + (x * x - 0.75) / 24 * phi(3)
        + 5 / (32 * pi) * (x - 1 / (20 * x)) * phi(4)
        + 7 / (64 * pi**2) * phi(5)
        + 7 / (256 * pi**3 * x) * phi(6)
    )
    return float(tm + te)


def periodic_coefficients(gap, period):
    """Energy per area and normal force per area, per a² at equal phase."""
    if not np.isfinite([gap, period]).all() or gap <= 0 or period <= 0:
        raise ValueError("Expected positive gap and wavelength")
    x = gap / period
    h = 1e-5 * x
    j = cross_amplitude(x)
    slope = (cross_amplitude(x + h) - cross_amplitude(x - h)) / (2 * h)
    return j / gap**5, (5 * j - x * slope) / gap**6
