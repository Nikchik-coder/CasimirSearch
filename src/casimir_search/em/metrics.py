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


@dataclass(frozen=True)
class ColumnFractions:
    both: float
    linear: float
    either: float
    transitions: int


def column_fractions(z, values):
    """Fraction below zero along parallel, equally weighted sampled columns.

    Count intervals by both endpoints, linear sign interpolation or either
    endpoint. The envelope assumes no missed sign reversals between samples.
    """
    z = np.asarray(z, dtype=float)
    u = np.asarray(values, dtype=float)
    if (
        z.ndim != 1
        or len(z) < 2
        or u.ndim != 2
        or len(u) != len(z)
        or not u.size
        or not np.isfinite(z).all()
        or not np.isfinite(u).all()
        or (np.diff(z) <= 0).any()
    ):
        raise ValueError("Expected finite columns sampled at increasing coordinates")
    a, b = u[:-1], u[1:]
    both = (a < 0) & (b < 0)
    either = (a < 0) | (b < 0)
    change = both != either
    fraction = both.astype(float)
    numerator = -np.minimum(a[change], b[change])
    fraction[change] = numerator / abs(a[change] - b[change])
    weights = np.diff(z) / (z[-1] - z[0])

    def average(r):
        return float(weights @ r.mean(axis=1))

    return ColumnFractions(
        average(both), average(fraction), average(either), int(change.sum())
    )
