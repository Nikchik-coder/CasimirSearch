"""Finite-wavelength linear vacuum response in a periodic magnetic field.

Only the background is periodic. Fermion momenta use infinite-space QED.
"""

import numpy as np
from scipy import constants as si
from scipy.special import roots_legendre

from .landau import COMPTON

SHAPES = ("straight", "torus", "bottle", "coupled", "twist", "chain", "finite")


def spectrum(shape, n, box=16):
    """Spectral curl and return flux, wavenumbers in inverse source widths."""
    k = 2 * np.pi * np.arange(-n, n + 1) / box
    x, y, z = np.meshgrid(k, k, k, indexing="ij", sparse=True)
    s = x * x + y * y + z * z
    g = np.exp(-s / 4)
    # A proportional to (-y,x,0) in position space.
    ax, ay, az = -1j * y * g, 1j * x * g, 0
    if shape == "torus":
        ax, ay, az = 0, 0, g
    elif shape == "bottle":
        ax *= np.cos(z)
        ay *= np.cos(z)
    elif shape == "coupled":
        ax *= np.cos(x)
        ay *= np.cos(x)
    elif shape == "straight":
        ax *= z == 0
        ay *= z == 0
    elif shape == "chain":
        ax *= 1 + 0.8 * np.cos(2 * z)
        ay *= 1 + 0.8 * np.cos(2 * z)
    elif shape == "twist":
        # Helical transverse vector potential with localized ends.
        ax = g * np.cosh(z)
        ay = -1j * g * np.sinh(z)
    elif shape != "finite":
        raise ValueError(shape)
    bx = y * az - z * ay
    by = z * ax - x * az
    bz = x * ay - y * ax
    transverse = abs(bx) ** 2 + abs(by) ** 2
    power = transverse + abs(bz) ** 2
    scale = power.sum()
    return s, z * z, power / scale, transverse / scale


def response(shape, n, width, rms_tesla, box=16):
    """Energy and axial metric stress averaged over a background cell."""
    s, z2, p, t = spectrum(shape, n, box)
    # Bin by integer |k|^2 before evaluating the polarization form factor.
    idx = np.rint(s * (box / (2 * np.pi)) ** 2).astype(int).ravel()

    def group(h):
        return np.bincount(idx, h.ravel())

    total, transverse, axial = group(p), group(t), group(p * z2) / width**2
    k2 = np.arange(len(total)) * (2 * np.pi / (box * width)) ** 2
    nodes, w = roots_legendre(64)
    u = (1 - nodes**2) / 4
    factor = si.alpha / np.pi * w * u
    polar = np.log1p(k2[:, None] * u) @ factor
    slope = (1 / (1 + k2[:, None] * u)) @ (factor * u)
    rho = rms_tesla**2 / (2 * si.mu_0)
    volume = (box * width * COMPTON) ** 3
    return {
        "field_J": rho * volume,
        "sea_J": -rho * volume * (total @ polar),
        "field_Nz_J_m3": 2 * rho * transverse.sum(),
        "sea_Nz_J_m3": -2 * rho * (transverse @ polar + axial @ slope),
        "source_rms_A_m2": rms_tesla * np.sqrt(total @ k2) / (COMPTON * si.mu_0),
    }
