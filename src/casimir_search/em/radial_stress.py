"""Two subtractions of the neutral concentric PEC Green function at fixed radius."""

import numpy as np
from scipy.special import roots_legendre


def response(a, R, r, modes, order, cutoff):
    """Return rho, radial and tangential stress, before volume averaging.

    Rows give the outer-only term, TE and TM increments, inner-only term,
    outer correction in the reverse representation and derivative wrt a.
    """
    r = np.atleast_1d(r)
    if not 0 < a < np.min(r) <= np.max(r) < R or min(order, modes, cutoff) <= 0:
        raise ValueError("Check the two PEC radii and integration rule")
    z, w = roots_legendre(order)
    k = (z + 1)[:, None] * (cutoff / 2)
    x = k * r
    total = np.zeros((6, 3, len(r)))
    weights = w[:, None] * cutoff / (16 * np.pi**2 * r**3)
    for l, h, t, b, j, v, g, alpha, beta in propagation(a, R, r, k, modes):
        m = l * (l + 1)
        A = 1 - alpha * beta
        B = 1 - alpha * beta * h * g / (j * b)
        weight = (2 * l + 1) * weights / (t + v)

        def field(y, d, m=m):
            tang = np.broadcast_to(m * y**2, x.shape)
            shared = d**2 - x * x * y**2
            return np.stack((shared + tang, shared - tang, tang))

        D = field(1 - beta, v + beta * t)
        N = field(1 + beta * g / b, v - beta * g / b * t)
        outer = -beta * (1 - g / b) * field(1, t)
        te = -alpha * D / A
        tm = alpha * h / j * N / B
        inside = alpha * (h / j - 1) * field(1, v)
        other = beta * (
            g / b * field(1 + alpha * h / j, t - alpha * h / j * v) / B
            - field(1 - alpha, t + alpha * v) / A
        )
        slope = alpha * (h + j) / a * ((m + (k * a) ** 2) / j**2 * N / B**2 - D / A**2)
        total += (weight * np.stack([outer, te, tm, inside, other, slope])).sum(axis=2)
    if not np.isfinite(total).all():
        raise ArithmeticError("Nonfinite stress")
    return total


def propagation(a, R, r, k, modes):
    """Normalized propagation to both interfaces in the vacuum gap."""
    x = k * r
    p, q = a / r, R / r
    points = np.stack([k * a * np.ones_like(x), x, k * R * np.ones_like(x)])
    square = points**2
    # Regular and decaying logarithmic derivatives. Do not form large powers.
    top = modes + int(np.ceil(np.max(k) * R)) + 40
    t = top + 1 + points
    regular = []
    for j in range(top, 1, -1):
        t = j + square / (j + t)
        if j <= modes + 1:
            regular.append(t)
    u = points
    ra = np.exp(-k * (r - a))
    rb = np.exp(-k * (R - r))
    for l in range(1, modes + 1):
        ra *= p * (l + u[1]) / (l + u[0])
        rb *= (l + u[2]) / (q * (l + u[1]))
        u = l + square / (l + u)
        h, t, b = regular.pop()
        j, v, g = u
        alpha = p * ra**2 * (t + v) / (h + j)
        beta = rb**2 * (b + g) / (q * (t + v))
        yield l, h, t, b, j, v, g, alpha, beta
