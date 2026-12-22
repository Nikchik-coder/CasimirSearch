"""Second variation of axial NEC, using wall derivatives rather than collocation."""

import numpy as np
from scipy.special import iv


def plane(n, cut):
    x, w = np.polynomial.legendre.leggauss(n)
    # Independent Cartesian grid for k>0 and signed p.
    k, p = np.meshgrid((x + 1) * cut / 2, x * cut)
    return (
        k.reshape(-1, 1),
        p.reshape(-1, 1),
        np.outer(w, w).ravel() * cut**2 / (4 * np.pi**2),
    )


def traces(k, p, z, d, h, l):
    q2 = k * k + p * p
    radial = (-1j * p * d - k * h) / q2
    phi1 = (1j * p * (d - z) + k * ((1 + q2) * h - l)) / q2
    return radial, phi1


def regular(k, p, z, phi):
    q = np.hypot(p, k)
    i = iv(1, q)
    j = q * iv(0, q) - i
    l = (q * q * phi - 1j * p * z) / k
    h = l * i / j
    d = z * j / i
    a = z / i
    b = l / j
    n = (1j * p * a[:, 0:1] + k * b[:, 0:1] - 1j * p * b[:, 1:] - k * a[:, 1:]) / q
    return n.real.ravel(), traces(k, p, z, d, h, l)


def variation(Q, n=80, cut=22.0):
    k, p, w = plane(n, cut)
    q = np.hypot(k, p)
    f = -q * np.hstack([1j * p, -k]) / (2 * np.pi * iv(1, q))
    g = np.hstack([k, -1j * p]) / (np.pi * (iv(0, q) + iv(2, q)))
    r0, h0 = traces(k, p, 0, f, g, 0)
    # Wronskian and modified Bessel equation simplify the zeroth order traces.
    dr = -r0
    dphi = (-3j * p * f - k * (q * q + 3) * g) / (q * q)
    out = np.zeros(3)
    for s in (-1, 1):
        a, (r1, h1) = regular(k, p + s * Q, -0.5 * (f + 1j * s * Q * r0), -0.5 * h0)
        out[1] += w @ a
        for t in (-1, 1):
            z = -0.5 * (1j * t * Q * r1) + 0.125 * (f - 2j * t * Q * dr)
            # Derivative of the first scattered longitudinal component.
            q1 = np.hypot(k, p + s * Q)
            z += 0.25 * (f + 1j * s * Q * r0) * (q1 * iv(0, q1) / iv(1, q1) - 1)
            b, _ = regular(k, p + (s + t) * Q, z, -0.5 * h1 - 0.125 * dphi)
            out[abs(s + t)] += w @ b
    return out
