"""Transverse dipole responses of a periodically rippled PEC cylinder.

Coordinates in units of mean radius. Write q² = k² + p². Only m=1
contributes to the axial null contraction at radius zero.
"""

import numpy as np
from scipy.integrate import quad
from scipy.special import iv, kv

from .passage import SI
from .tunnels import D


def polar(n, cut):
    x, w = np.polynomial.legendre.leggauss(n)
    r = (1 + x[:, None]) * cut / 2
    phi = np.pi * (1 + x) / 2
    return (
        (r * np.sin(phi)).ravel(),
        (r * np.cos(phi)).ravel(),
        (r * w[:, None] * w * cut / (8 * np.pi)).ravel(),
    )


def coefficients(x):
    G = 2 / (iv(0, x) + iv(2, x))
    # q I1' - I1 = q I2.
    a = iv(2, x) * G / (x * iv(1, x))
    return G, a


def derivative(Q, n, cut):
    """First variation per unit dimensionless outward radius, Fourier mode Q."""
    k, p, w = polar(n, cut)
    s = p + Q
    g, a = coefficients(np.hypot(k, p))
    h, b = coefficients(np.hypot(k, s))
    term = (
        (k * k - s * s) * g * b
        + (k * k - p * p) * a * h
        + (k**4 - p * p * s * s) * a * b
        + (p * s - k * k) * g * h
    )
    return w @ term / (2 * np.pi)


def cylinder(n, cut):
    k, p, w = polar(n, cut)
    q = np.hypot(k, p)
    ratio = kv(1, q) / iv(1, q) - (kv(0, q) + kv(2, q)) / (iv(0, q) + iv(2, q))
    return w @ ((p * p - k * k) * ratio) / (2 * np.pi)


def scattering(k, p, Q, eps, M):
    """Independent Rayleigh boundary solve. Return all reflected axial harmonics."""
    j = np.arange(-M, M + 1)
    phase = 2 * np.pi * np.arange(len(j)) / len(j)
    r = 1 + eps * np.cos(phase)[:, None]
    slope = -eps * Q * np.sin(phase)[:, None]
    shift = np.exp(1j * phase[:, None] * j)
    s = p[:, None, None] + Q * j
    k = k[:, None, None]
    q = np.hypot(k, s)
    # Columns are regular electric and magnetic longitudinal waves.
    x = q * r
    I = iv(1, x) * shift
    Ir = q * (iv(0, x) + iv(2, x)) * 0.5 * shift

    def traces(v, d, b):
        return (
            v - slope * 1j * b * d / (k * k + b * b),
            -slope * k * v / (r * (k * k + b * b)),
            1j * b * v / (r * (k * k + b * b)),
            k * d / (k * k + b * b),
        )

    A, B, C, H = traces(I, Ir, s)

    def join(a, b, c, d):
        return np.concatenate(
            [np.concatenate([a, b], -1), np.concatenate([c, d], -1)], -2
        )

    U = join(A, B, C, H)
    b = p[:, None, None]
    y = np.hypot(k, b)
    K = kv(1, y * r)
    Kr = -y * (kv(0, y * r) + kv(2, y * r)) * 0.5
    e, f, g, h = traces(K, Kr, b)
    rhs = join(
        1j * b * e + k * f, -k * e - 1j * b * f, 1j * b * g + k * h, -k * g - 1j * b * h
    ) * (-y / (2 * np.pi))
    norm = np.max(abs(U), axis=1, keepdims=True)
    coef = np.linalg.solve(U / norm, rhs) / norm.swapaxes(1, 2)
    a, t = np.split(coef, 2, axis=1)
    return (
        1j * s[:, 0] * a[:, :, 0]
        + k[:, 0] * t[:, :, 0]
        - 1j * s[:, 0] * t[:, :, 1]
        - k[:, 0] * a[:, :, 1]
    ) / q[:, 0]


def modes(Q, eps, M, n, cut):
    k, p, w = polar(n, cut)
    coef = 0
    for start in range(0, len(k), 128):
        i = slice(start, start + 128)
        coef += w[i] @ scattering(k[i], p[i], Q, eps, M)
    if abs(coef.imag).max() > 1e-8:
        raise ArithmeticError("Broken reflection")
    return coef.real


def periodic(scale, eps, q):
    M, n, cut = [(3, 28, 17), (5, 40, 22), (7, 54, 28)][q]
    Q = 2 * np.pi / ((1 - eps) * scale)
    a = modes(Q, eps, M, n, cut)
    # Real symmetric Fourier representation around the widest cross section.
    j = np.arange(-M, M + 1)
    coeff = np.bincount(abs(j), a)
    t = np.linspace(-0.5, 0.5, 2001)
    f = np.cos(2 * np.pi * t[:, None] * np.arange(M + 1)) @ coeff
    unit = SI * (100 * (1 - eps) / D) ** 4
    z = t * scale * D
    boundary = 0
    if f[len(t) // 2] < 0:
        edge = np.flatnonzero(f[len(t) // 2 :] >= 0)
        if len(edge):
            i = edge[0] + len(t) // 2
            boundary = np.interp(0, f[i - 1 : i + 1], z[i - 1 : i + 1])
        else:
            boundary = z[-1]
    strength = derivative(Q, n, cut)
    negative = np.trapezoid(np.maximum(0, -f), z) * unit
    positive = np.trapezoid(np.maximum(0, f), z) * unit
    return {
        "scale": scale,
        "eps": eps,
        "q": q,
        "Q": Q,
        "cylinder": cylinder(n, cut),
        "linear": strength,
        "slope": coeff[1] / eps,
        "harmonic": coeff[1] * unit,
        "center": f[len(t) // 2] * unit,
        "minimum": f.min() * unit,
        "maximum": f.max() * unit,
        "length": 2 * boundary,
        "mean": coeff[0] * unit,
        "negative": negative,
        "positive": positive,
        "ratio": positive / negative if negative else None,
        "edge": unit * abs(coeff[-1]),
        "closure": (positive - negative) - coeff[0] * unit * scale * D,
    }


def clamped():
    """Dimensionless clamped-beam constant from the symmetric ground mode."""
    from scipy.optimize import brentq

    a = brentq(lambda x: np.cos(x) * np.cosh(x) - 1, 4, 5)

    def u(t, sign=1):
        return np.cosh(a * t) / np.cosh(a / 2) - sign * np.cos(a * t) / np.cos(a / 2)

    den = quad(lambda x: u(x) ** 2, -0.5, 0.5)[0]
    num = quad(lambda x: (a * a * u(x, -1)) ** 2, -0.5, 0.5)[0]
    return a, num / den
