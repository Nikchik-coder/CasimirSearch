"""Noncompact 3+1-dimensional Gaussian flux tubes at quadratic order."""

from math import pi

import numpy as np
from scipy import constants as si
from scipy.special import roots_legendre

from .landau import COMPTON


def return_flux(width, ratio, amplitude, nodes):
    """Gaussian core and opposing broad Gaussian with exactly equal flux.

    Width in electron reduced Compton lengths. Amplitude is the core
    normalization in tesla. Return classical and O(B^2) on-shell vacuum
    polarization energies per length in J/m.
    """
    if width <= 0 or ratio <= 1 or amplitude < 0:
        raise ValueError("invalid tube")
    q, w = roots_legendre(nodes)
    x = 0.5 * (q + 1)
    u = x * (1 - x)
    k = 8 * x[:, None]
    pi_r = si.alpha / pi * (np.log1p(u * (k / width) ** 2) @ (w * u))
    spectral = np.exp(-k * k / 4) - np.exp(-((k * ratio) ** 2) / 4)
    measure = 4 * w * k[:, 0] * spectral[:, 0] ** 2
    norm = pi * (amplitude * width * COMPTON) ** 2 / (4 * si.mu_0)
    return (
        norm * (1 + ratio**-2 - 4 / (1 + ratio**2)),
        norm * measure.sum(),
        -norm * (measure @ pi_r),
    )
