"""Neutral outer shell in vacuum. Propagate its exterior load to its inner face."""

import numpy as np
from scipy.special import ive


def regular(x, modes):
    # Regular modified Riccati-Bessel slopes. Use a scaled Bessel ratio only
    # at large arguments to avoid both underflow and a very long recurrence.
    top = modes + 60
    hi = x > 20
    h = top + 1 + x
    if hi.any():
        X = x[hi]
        h[hi] = top + 1 + X * ive(top + 1.5, X) / ive(top + 0.5, X)
    slopes = []
    for i in range(top, 1, -1):
        h = i + x * x / (i + h)
        if i <= modes + 1:
            slopes.append(h)
    return slopes


def coating(k, km, inv, R, S, modes):
    if not R < S:
        raise ValueError("Positive film required")
    x = km * R
    y = km * S
    outside = k * S
    a, b = regular(x, modes), regular(y, modes)
    A, B, C = x, y, outside
    P = np.exp(-2 * (y - x)) * np.divide(
        np.expm1(-2 * x), np.expm1(-2 * y), out=np.full_like(x, R / S), where=y > 0
    )
    for l in range(1, modes + 1):
        h, j = a.pop(), b.pop()
        P = P * (R / S) ** 2 * (l + j) / (l + h) * (l + B) / (l + A)
        A = l + x * x / (l + A)
        B = l + y * y / (l + B)
        C = l + outside**2 / (l + C)
        loads = []
        for m in (1, inv):
            z = P * (m * B - C) / (m * j + C)
            loads.append(m * (A - h * z) / (1 + z))
        yield loads
