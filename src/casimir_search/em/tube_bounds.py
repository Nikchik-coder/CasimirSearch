"""Conditional static Maxwell sampling bounds. Lengths in nm, stress in SI."""

import numpy as np
from scipy.constants import c, hbar
from scipy.optimize import brentq

from .guide_modes import clamped

HC = hbar * c * 1e36
ROOT, BEAM = clamped()
ELECTRIC = 0.08055503


def limit(width, d, constant=BEAM):
    """Bound on the magnitude of a negative clamped-weight average."""
    if width <= 0 or d <= 0:
        raise ValueError("Positive width and clearance required")
    return (
        HC
        * constant
        / (6 * np.pi**2 * (2 * d) ** 2 * (np.hypot(width, 2 * d) + width) ** 2)
    )


def weighted(t, values):
    """Values at increasing normalized positions spanning [-1/2,1/2]."""
    if not np.allclose([t[0], t[-1]], [-0.5, 0.5]) or np.any(np.diff(t) <= 0):
        raise ValueError("Invalid clamped sampling grid")
    u = np.cosh(ROOT * t) / np.cosh(ROOT / 2) - np.cos(ROOT * t) / np.cos(ROOT / 2)
    return np.trapezoid(values * u**2, t) / np.trapezoid(u**2, t)


def distance(width, d, amount, fraction=0.5):
    """Two-sided padding needed for a positive contribution, in nm.

    Lower estimate assumes a static passive electric PEC-ball comparator.
    Upper estimate requires the tube sampling inequality. Amount in nJ/m².
    """
    if not 0 < fraction < 1 or amount <= 0 or min(d, width) <= 0:
        raise ValueError("Require positive lengths and amount, and a proper fraction")
    lower = amount * fraction / (2 * (4 * ELECTRIC / 3) * HC / d**4)

    def f(delta):
        return (
            HC * (width + 2 * delta) ** 2 / (4 * np.pi**2 * d**2 * delta**3)
            - (1 - fraction) * amount
        )

    high = max(width, d)
    while f(high) > 0:
        high *= 2
    return lower, brentq(f, min(width, d) * 1e-8, high)
