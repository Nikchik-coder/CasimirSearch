"""Imaginary-axis planar reflection and local stress in a symmetric vacuum gap."""

import numpy as np
from scipy.constants import c, e, hbar, k

from .interiors import unit_rule

# Rakic et al. Applied Optics 37 (1998) Tables 1 & 2, LD, energies in eV.
# wp, free strength, damping, bound (strength, damping, resonance).
METALS = {
    "Au": (
        9.03,
        0.760,
        0.053,
        [
            (0.024, 0.241, 0.415),
            (0.010, 0.345, 0.830),
            (0.071, 0.870, 2.969),
            (0.601, 2.494, 4.304),
            (4.384, 2.214, 13.32),
        ],
    ),
    "Ag": (
        9.01,
        0.845,
        0.048,
        [
            (0.065, 3.886, 0.816),
            (0.124, 0.452, 4.481),
            (0.011, 0.065, 8.185),
            (0.840, 0.916, 9.083),
            (5.646, 2.419, 20.29),
        ],
    ),
    "Al": (
        14.98,
        0.523,
        0.047,
        [
            (0.227, 0.333, 0.162),
            (0.050, 0.312, 1.544),
            (0.166, 1.351, 1.808),
            (0.030, 3.382, 3.473),
        ],
    ),
}


def dispersion(z, gap, model):
    """Return (epsilon-1)*z², Drude strength and damping in normalized units."""
    plasma, f, g, poles = METALS[model if model in METALS else "Au"]
    if model not in METALS and model not in ("plasma", "Drude"):
        raise ValueError(model)
    unit = hbar * c / (gap * e)
    omega2 = f * (plasma / unit) ** 2
    xi = z * unit
    if model == "plasma":
        change = np.full_like(z, omega2)
    else:
        change = omega2 * xi / (xi + g)
        if model in METALS:
            for strength, width, resonance in poles:
                change = change + z * z * strength * plasma**2 / (
                    resonance**2 + xi * (xi + width)
                )
    return change, omega2, g / unit


def reflect(q, z, gap, model, thickness=0.0, beta=0.0):
    """Dimensionless vacuum decay q and Matsubara frequency z. Zero thickness denotes bulk."""
    if model == "PEC":
        return -np.ones_like(q), np.ones_like(q)
    if beta and (model != "Drude" or thickness):
        raise ValueError("Hard-wall longitudinal model is for bulk Drude only")
    change, omega2, damping = dispersion(z, gap, model)
    qt = np.sqrt(q * q + change)
    rs = -change / (q + qt) ** 2
    inv = np.divide(z * z, z * z + change, out=np.zeros_like(z), where=z > 0)
    p = qt * inv
    if beta:
        longitudinal = np.sqrt(
            q * q - z * z + (z * (z + damping) + omega2) * (c / beta) ** 2
        )
        p = p + (1 - inv) * (q * q - z * z) / longitudinal
    rp = (q - p) / (q + p)
    if thickness:

        def slab(r):
            transmission = -np.expm1(-2 * qt * thickness / gap)
            return r * transmission / (1 - r * r * (1 - transmission))

        return slab(rs), slab(rp)
    return rs, rp


def stress(
    gap,
    model,
    temperature=0.0,
    thickness=0.0,
    *,
    beta=0.0,
    order=88,
    cut=64.0,
    fraction=0.30,
):
    """Sopova-Ford stress. Mean over a central fraction, and center value.
    Return boundary-induced, bath and total terms in hbar c/gap^4.
    """
    if (
        gap <= 0
        or temperature < 0
        or thickness < 0
        or beta < 0
        or not 0 < fraction < 1
        or order < 2
        or cut <= 0
    ):
        raise ValueError("Invalid thermal or geometric data")
    theta = k * temperature * gap / (hbar * c)
    x, w = unit_rule(order)
    total = np.zeros(4)
    if theta:
        step = 2 * np.pi * theta
        z = np.arange(0, cut, step)
        weights = np.full_like(z, step)
        weights[0] *= 0.5
    else:
        # q and mu=z/q. Quadratic spacing for the grazing Drude layer.
        z = x * x
        weights = 2 * x * w
    for start in range(0, len(z), 128):
        b = z[start : start + 128, None]
        a = weights[start : start + 128, None]
        if theta:
            q = b + cut * x
            weight = a * (cut * w)
        else:
            q = cut * x[None, :]
            b = b * q
            weight = a * (cut * w) * q
        rs, rp = reflect(q, b, gap, model, thickness, beta)
        den = np.exp(-2 * q)
        loop = rs**2 * den / (rs**2 * den - 1) + rp**2 * den / (rp**2 * den - 1)
        single = (rs / (1 - rs * rs * den) + rp / (1 - rp * rp * den)) * (q * q - b * b)
        mean = (
            np.exp(-q * (1 - fraction))
            * (-np.expm1(-2 * q * fraction))
            / (2 * q * fraction)
        )
        for i, v in enumerate(
            [loop * q * q, loop * b * b, single * np.exp(-q), single * mean]
        ):
            total[i] += np.sum(weight * v) / (2 * np.pi**2)
    normal, bulk, mid, avg = total
    bath = np.pi**2 * theta**4 / 15
    U = bulk + avg + bath
    p = normal + bath / 3
    return {
        "center": bulk + mid,
        "mean": bulk + avg,
        "uniform": bulk,
        "bath": bath,
        "total_center": bulk + mid + bath,
        "total_mean": U,
        "net_load": normal,
        "pz": p,
        "px": (U - p) / 2,
        "null_z": U + p,
        "null_x": U + (U - p) / 2,
    }
