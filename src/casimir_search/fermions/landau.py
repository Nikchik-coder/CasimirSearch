"""Free 3+1 Dirac determinant, one compact dimension parallel to B."""

from math import pi

import numpy as np
from scipy import constants as si
from scipy.special import kv

HC = si.hbar * si.c
COMPTON = si.hbar / (si.m_e * si.c)
B_CRIT = si.hbar / (si.e * COMPTON**2)
# Each output is in units hbar c / L**4.
FIELDS = ("free", "rho", "pz", "pt", "nz")


def theta(y, phase, xp):
    """Return winding sum minus 1, and its log temperature derivative.

    Use the modular transform above y=sqrt(proper time)*temperature=0.35.
    Phase is in turns, between zero and one half.
    """
    u = xp.maximum(y, 1e-40)
    delta, derivative, modes, slope = (xp.zeros_like(y) for _ in range(4))
    for j in range(1, 7):
        a = (0.5 * j / u) ** 2
        w = 2 * xp.cos(2 * pi * j * phase) * xp.exp(-a)
        delta = delta + w
        derivative = derivative + 2 * a * w
    for j in range(-4, 5):
        a = (2 * pi * u * (j + phase)) ** 2
        w = 2 * pi**0.5 * u * xp.exp(-a)
        modes = modes + w
        slope = slope + w * (1 - 2 * a)
    return (
        xp.where(y < 0.35, delta, modes - 1),
        xp.where(y < 0.35, derivative, slope),
        modes,
    )


def determinant(parameters, step=0.1, xp=np):
    """Rows [eB L^2, mL, TL, twist in turns], return compact excess and bath.

    Subtract the infinite line at identical B,T. The separate thermal
    contribution on that line references its T=0 vacuum.
    """
    values = np.asarray(parameters, dtype=np.float64)
    if (
        values.ndim != 2
        or values.shape[1] != 4
        or not np.isfinite(values).all()
        or np.any(values < 0)
        or np.any(values[:, 3] > 0.5)
        or not 0.01 <= step <= 0.25
    ):
        raise ValueError("invalid compact Dirac inputs")
    b, m, temp, phase = xp.asarray(values).T[:, :, None]
    s = xp.exp(xp.arange(-33.0, 74.0, step, dtype=xp.float64))[None, :]
    root = xp.sqrt(s)
    spatial = theta(root, phase, xp)[0]
    delta, slope, modes = theta(temp * root, 0.5, xp)
    thermal = xp.where(temp * root < 0.35, 1 + delta, modes)
    x = b * s
    # h = x coth x is the sum over spin-resolved Landau levels.
    clipped = xp.maximum(x, 1e-6)
    h = xp.where(x < 1e-6, 1 + x * x / 3, clipped / xp.tanh(clipped))
    # h - x h' = (x/sinh x)^2
    g = xp.where(
        x < 1e-6, 1 - x * x / 3, (clipped / xp.sinh(xp.minimum(clipped, 350))) ** 2
    )
    y = m * m * s
    measure = step * xp.exp(-y) / (8 * pi * pi * s * s)

    def integrate(w, d, bulk):
        f = (measure * h * w).sum(axis=1)
        rho = f - (measure * h * d).sum(axis=1)
        pt = -(measure * g * w).sum(axis=1)
        pz = -f if bulk else rho - 2 * pt + 2 * (measure * h * y * w).sum(axis=1)
        return xp.stack((f, rho, pz, pt, rho + pz), axis=1)

    return xp.stack(
        (
            integrate(spatial * thermal, spatial * slope, False),
            integrate(delta, slope, True),
        ),
        axis=1,
    )


def independent(b, mass, phase, cutoff=45):
    """Zero-temperature winding and direct Landau sum, b>0."""
    if b <= 0 or mass < 0:
        raise ValueError("requires positive B and nonnegative mass")
    f = pt = trace = 0.0
    for n in range(int(cutoff**2 / (2 * b)) + 1):
        gap = (mass**2 + 2 * n * b) ** 0.5
        if gap == 0:
            f += b * (phase * phase - phase + 1 / 6)
            continue
        j = np.arange(1, int(cutoff / gap) + 1)
        factor = b * (1 if n == 0 else 2) / pi**2 * np.cos(2 * pi * phase * j)
        f += np.sum(factor * gap * kv(1, j * gap) / j)
        shared = np.sum(factor * kv(0, j * gap))
        trace -= mass**2 * shared
        pt -= n * b * shared
    pz = f - 2 * pt - trace
    return np.array([f, f, pz, pt, f + pz])


def units(length, field, electron_fraction, kelvin, phase):
    return [
        si.e * field * length**2 / si.hbar,
        electron_fraction * length / COMPTON,
        si.k * kelvin * length / HC,
        phase,
    ]


def accounting(length, field, area, rho, nz):
    """Per compact period, including separate classical field cost."""
    density = HC / length**4
    magnetic = field**2 / (2 * si.mu_0)
    return {
        "modes": field * area * si.e / si.h,
        "area_m2": area,
        "rho_J_m3": rho * density,
        "nz_J_m3": nz * density,
        "negative_J": max(0.0, -rho) * density * area * length,
        "negative_length_m": length if nz < 0 else 0.0,
        "nz_line_J_m2": nz * density * length,
        "field_J_m3": magnetic,
        "field_J": magnetic * area * length,
        "field_mass_equivalent_kg": magnetic * area * length / si.c**2,
    }
