"""Leading Euler–Heisenberg ray corrections. No extrapolation to a signal front."""

import numpy as np
from scipy.constants import alpha, c, hbar, m_e
from scipy.interpolate import PchipInterpolator

REDUCED = hbar / (m_e * c)
G = 2 * alpha**2 / 45 * REDUCED**4 / (hbar * c)
INDEX = 5.5 * G


def phase_time(integral):
    """Signed equivalent phase time in seconds from integral in nJ/m²."""
    return integral * INDEX * 1e-9 / c


def polarized(electric, magnetic):
    """Index eigenvalues along z. Renormalized transverse correlators in J/m³.

    Electric and magnetic inputs include epsilon0 and 1/mu0 respectively.
    Assume zero symmetrized electric-magnetic cross terms.
    """
    e, b = map(np.asarray, (electric, magnetic))
    if e.shape != b.shape or e.shape[-2:] != (2, 2):
        raise ValueError("Expected matched transverse matrices")
    if any(
        not np.isfinite(t).all() or not np.allclose(t, t.swapaxes(-1, -2))
        for t in (e, b)
    ):
        raise ValueError("Expected symmetric finite correlators")
    J = np.array([[0, -1], [1, 0]])
    # Isotropic trace terms cancel between epsilon and mu.
    matrix = 4 * e + 7 * b + J.T @ (4 * b + 7 * e) @ J
    return np.linalg.eigvalsh(matrix) * G


def segment(z, values, length):
    """Maximum integrated phase advance between any two ordered points inside the body.

    Extrema of a primitive occur at endpoints and stress zeros. Shared endpoints
    represent no advance. Running maximum respects the direction of propagation.
    """
    f = PchipInterpolator(z, values, extrapolate=False)
    if length <= 0 or z[0] > -length / 2 or z[-1] < length / 2:
        raise ValueError("The entire path must be sampled")
    roots = f.roots()
    a = length / 2
    x = np.r_[-a, roots[abs(roots) < a], a]
    primitive = f.antiderivative()
    y = primitive(x)
    j = int(np.argmax(np.maximum.accumulate(y) - y))
    i = int(y[: j + 1].argmax())
    return float(x[i]), float(x[j]), float(y[i] - y[j])


def fixed_window(z, values, length, width):
    """Minimize the integral on a sliding window by solving piecewise cubics."""
    if width <= 0 or width > length:
        raise ValueError("Invalid path length")
    f = PchipInterpolator(z, values, extrapolate=False)
    p = f.antiderivative()
    if length == width:
        return -length / 2, p(length / 2) - p(-length / 2)
    a = -length / 2
    b = length / 2 - width
    endpoints = np.r_[z, z - width]
    x = np.unique(np.r_[a, endpoints[(endpoints > a) & (endpoints < b)], b])
    mid = (x[1:] + x[:-1]) / 2
    # F'(s)=N(s+w)-N(s). Coefficients in powers of (s-mid).
    from scipy.interpolate import PPoly

    deriv = [
        (f(mid + width, d) - f(mid, d)) / div
        for d, div in [(3, 6), (2, 2), (1, 1), (0, 1)]
    ]
    h = np.diff(x) / 2
    A, B, C, D = deriv
    coeff = np.array(
        [
            A,
            B - 3 * h * A,
            C - 2 * h * B + 3 * h * h * A,
            D - h * C + h * h * B - h**3 * A,
        ]
    )
    roots = PPoly(coeff, x, extrapolate=False).roots()
    s = np.r_[a, roots[(roots > a) & (roots < b)], b]
    integrals = p(np.minimum(s + width, length / 2)) - p(s)
    i = int(integrals.argmin())
    return s[i], integrals[i]


def segment_bound(length, d):
    """Conditional upper bound in seconds for any segment, with lengths in nm.

    Dyadic partition of unity using paired sin and cos transitions. Uses the
    static tube sampling inequality and a conservative magnetic ball constant.
    """
    if not 0 < d or not 0 < length:
        raise ValueError("Positive lengths required")
    x = length / d
    M = 4 * 0.119 / 3
    cost = x * M
    n = 1
    J = (3 * np.pi**2 + 81 * np.pi**4 / 630) / 2
    # Transition widths h, 2h, ..., 2^(n-1)h, ..., 2h, h.
    while 2 * (2**n - 1) <= x:
        h = x / (2 * (2**n - 1))
        factors = 40.5 - 32.5 / 2 ** (n - 1)
        cost = min(cost, h * M + J * factors / (96 * np.pi**2 * h))
        n += 1
    return cost * INDEX * hbar / (d * 1e-9) ** 3
