"""Signed target observables and comparisons for uniformly weighted samples."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Metrics:
    mean: float
    negative_energy: float
    negative_volume: float


def measure(density, volume):
    u = np.asarray(density, dtype=np.float64)
    if not u.size or not np.isfinite(u).all() or not np.isfinite(volume) or volume <= 0:
        raise ValueError("Expected finite samples and a positive target volume")
    return Metrics(
        float(u.mean()),
        float(np.minimum(u, 0).mean() * volume),
        float((u < 0).mean() * volume),
    )


def variation(previous, current):
    """Relative step against the earlier estimate. Zero to nonzero is unbounded."""
    if not np.isfinite([previous, current]).all():
        raise ValueError("Nonfinite convergence estimate")
    if previous == 0:
        return 0.0 if current == 0 else float("inf")
    return abs(current - previous) / abs(previous)
