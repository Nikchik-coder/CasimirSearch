"""Integrated energy minus tension, with contact terms fixed at large distance."""

from dataclasses import dataclass
from math import pi, sqrt

import numpy as np


@dataclass(frozen=True)
class ForceBound:
    lower: float
    upper: float
    lower_sd_ceiling: float
    upper_sd_ceiling: float


def moment_increment(x, force, errors) -> ForceBound:
    """Bound Δ(V-RV') in ħc/r₀ using right/left sums of a decreasing force.

    The reported errors cap standard deviations of *linear endpoints*
    for any covariance matrix with the supplied diagonal. No interpolation.
    """
    x, f, sd = (np.asarray(v, float) for v in (x, force, errors))
    if (
        x.ndim != 1
        or len(x) < 2
        or x.shape != f.shape
        or f.shape != sd.shape
        or not np.isfinite([x, f, sd]).all()
        or x[0] <= 0
        or np.any(sd < 0)
        or np.any(np.diff(x) <= 0)
        or np.any(np.diff(f) > 0)
    ):
        raise ValueError("need increasing radii and non-increasing force")

    def weights(z):
        return np.diff(np.r_[0.0, z, 0.0])

    lo = weights(x[:-1])
    hi = weights(x[1:])
    return ForceBound(lo @ f, hi @ f, abs(lo) @ sd, abs(hi) @ sd)


def string_state(r: float, tension: float, *, root: bool = False):
    """Endpoint-subtracted E, positive force and E/R-F, in natural units."""
    if min(r, tension) <= 0:
        raise ValueError("require positive R and tension")
    k = pi / 12
    if root:
        x = 1 - 2 * k / (tension * r * r)
        if x <= 0:
            raise ValueError("outside the real square-root branch")
        return tension * r * sqrt(x), tension / sqrt(x), -2 * k / (r * r * sqrt(x))
    return tension * r - k / r, tension + k / r**2, -2 * k / r**2


def regulated_modes(epsilon: float) -> float:
    """Two transverse Dirichlet fields, exponential cutoff at dimensionless ε.

    Return R δE/(ħc), continuum integral removed with the same regulator.
    """
    if not 0 < epsilon <= 1:
        raise ValueError("cutoff must lie in (0,1]")
    j = np.arange(1, 1 + int(np.ceil(50 / epsilon)))
    return pi * (np.dot(j, np.exp(-epsilon * j)) - 1 / epsilon**2)
