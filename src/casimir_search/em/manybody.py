"""Irreducible contributions for a complete Boolean lattice of fixed bodies."""

import numpy as np


def irreducible(values, count):
    """Möbius inversion on subset masks. Empty-space subtraction is required."""
    if count < 1 or set(values) != set(range(1, 1 << count)):
        raise ValueError("Supply each nonempty subset exactly once")
    v = np.stack(
        [np.zeros_like(values[1]), *[values[i] for i in range(1, 1 << count)]]
    ).astype(float)
    if not np.isfinite(v).all():
        raise ValueError("Nonfinite observable")
    for bit in range(count):
        step = 1 << bit
        for start in range(step, len(v), step * 2):
            v[start : start + step] -= v[start - step : start]
    return v


def orders(terms):
    if len(terms) < 2 or len(terms) & (len(terms) - 1):
        raise ValueError("Need a complete lattice")
    return np.stack(
        [
            sum(terms[i] for i in range(len(terms)) if i.bit_count() == k)
            for k in range(1, len(terms).bit_length())
        ]
    )
