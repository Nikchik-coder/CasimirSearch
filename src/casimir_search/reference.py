"""Independent exterior sphere partial-wave benchmark."""

import numpy as np
from scipy.special import spherical_in, spherical_kn

from .quadrature import rule

PI = np.pi


def sphere_exact(b=0.34, d=1.34, lmax=16):
    """Independent exterior spherical partial waves, probe on the polar axis."""
    f, w = rule(80, 0.0, 25.0)
    l = np.arange(lmax + 1)[:, None]

    def K(t, der=False):
        return 2 / PI * spherical_kn(l, t, derivative=der)

    ratio = spherical_in(l, b * f) / K(b * f)
    modes = (2 * l + 1) * f**3 * ratio * (K(d * f) ** 2 - K(d * f, True) ** 2)
    return modes.sum(axis=0) @ w / (4 * PI**2)
