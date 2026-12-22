"""Imaginary-frequency sensitivity models. Length in m, thickness labels in nm."""

from functools import partial

import numpy as np
from scipy.constants import c, e, hbar
from scipy.special import roots_jacobi

from .coated import regular
from .films import METALS

# Wilbrandt et al. Coatings 12 (2022), Table 6, evaporation, cm^-1.
# wp, gammaD, onset, width, J, gamma, A, B, J0, gamma0
EVAP = {
    16.3: (103963, 822.3, 12055, 43681, 263706, 1811.7, 0.176, 3.879, 234658, 112896),
    22.4: (105581, 781.2, 11982, 49097, 274932, 1638.2, 0.199, 4.454, 143772, 88830),
    29.7: (106440, 767.5, 11941, 62348, 284404, 1546.6, 0.214, 5.652, 230593, 125819),
    37.5: (108328, 811.8, 11881, 93918, 293826, 1480.1, 0.225, 8.727, 1057703, 259820),
}


def evaporated(t, order=40):
    return partial(_evap, t=t, order=order)


def _evap(z, L, t, order):
    wp, d, a, w, j, g, A, B, j0, g0 = EVAP[t]
    scale = 2 * np.pi * 100 * L
    nu = z / scale
    x, p = roots_jacobi(order, B - 1, A - 1)

    def osc(freq, width):
        return 2 / np.pi * freq / (freq**2 + (nu + width) ** 2)

    beta = sum(
        q * osc(a + w * (u + 1) / 2, g) for u, q in zip(x, p / p.sum(), strict=True)
    )
    return (wp * scale) ** 2 * nu / (nu + 2 * d) + z * z * (
        j * beta + j0 * osc(65000, g0)
    )


def sapphire(z, L):
    # Malitson-Dodge ordinary ray, analytic continuation as a proxy.
    x = z * 1e-6 / (2 * np.pi * L)
    return 1 + sum(
        a / (1 + (x * b) ** 2)
        for a, b in [
            (1.4313493, 0.0726631),
            (0.65054713, 0.1193242),
            (5.3414021, 18.028251),
        ]
    )


def hard_wall(z, L, R, S, modes, beta=1.5e6):
    """TM surface admittance increments. Neglect exponentially small
    longitudinal transmission between faces, retain transverse transmission."""
    wp, f, g, poles = METALS["Al"]
    unit = hbar * c / (L * e)
    xi = z * unit
    bound = 1 + sum(u * wp**2 / (v**2 + xi * (xi + d)) for u, d, v in poles)
    strength = wp**2 * f
    a = xi * (xi + g)
    delta = 1 / bound - a / (bound * a + strength)
    kl = c / beta * np.sqrt(a + strength / bound) / unit
    if np.min(kl) * (S - R) < 32:
        raise ValueError("Overlapping longitudinal layers")
    H = regular(kl * S, modes)
    G = kl * R
    for l in range(1, modes + 1):
        G = l + (kl * R) ** 2 / (l + G)
        yield delta * l * (l + 1) / (G + 1), delta * l * (l + 1) / (H.pop() - 1)
