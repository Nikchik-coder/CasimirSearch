"""Finite and bulk planar arrays. Fields in vacuum, in hbar c / gap^4."""

import numpy as np
from scipy.constants import c, hbar, k

from .films import dispersion, reflect
from .interiors import unit_rule


def scattering(q, z, gap, film, model, eta):
    if model == "sheet":
        if eta <= 0:
            raise ValueError("Positive sheet conductivity required")
        s = -eta * z / (q + eta * z)
        p = eta * q / (z + eta * q)
        return ((s, 1 + s), (p, 1 - p))
    if model == "PEC":
        u = np.ones_like(q)
        return ((-u, 0 * u), (u, 0 * u))
    if gap < 499.99e-9 or film < 49.99e-9:
        raise ValueError("Outside bulk optical screening window")
    change = dispersion(z, gap, model)[0]
    a = np.sqrt(q * q + change) * film / gap
    d = np.exp(-a)
    g = -np.expm1(-2 * a)

    def slab(r):
        den = 1 - r * r + r * r * g
        return r * g / den, d * (1 - r * r) / den

    return tuple(map(slab, reflect(q, z, gap, model)))


def mirror(r, t, e, n):
    """Reflection by n adjacent films. n=None is the passive periodic root."""
    if n is None:
        b = 1 + (r * r - t * t) * e
        return (
            2
            * r
            / (
                b
                + np.sqrt(
                    np.maximum(
                        0,
                        (b - 2 * np.abs(r) * np.sqrt(e))
                        * (b + 2 * np.abs(r) * np.sqrt(e)),
                    )
                )
            )
        )
    if not isinstance(n, int) or n < 1:
        raise ValueError("Positive integer film count required")
    x = r
    for _ in range(n - 1):
        x = r + t * t * e * x / (1 - r * e * x)
    return x


def modes(theta, order, cut):
    x, w = unit_rule(order)
    if not theta:
        q = cut * x[None, :]
        yield q, q * x[:, None] ** 2, 2 * x[:, None] * w[:, None] * (cut * w) * q
    else:
        step = 2 * np.pi * theta
        for start in range(0, int(np.ceil(cut / step)), 128):
            j = np.arange(start, min(start + 128, int(np.ceil(cut / step))))[:, None]
            z = step * j
            yield z + cut * x, z, step * np.where(j == 0, 0.5, 1.0) * cut * w


def gap_stress(
    gap,
    film,
    model,
    T=0,
    *,
    left=None,
    right=None,
    eta=0.01146,
    order=72,
    cut=48,
    fraction=0.30,
    bins=16,
):
    """Mean over central fraction and point samples at equally spaced midpoints.
    left/right count metal films extending away from this vacuum gap.
    """
    if (
        gap <= 0
        or film < 0
        or T < 0
        or not 0 < fraction < 1
        or order < 2
        or bins < 1
        or cut <= 0
    ):
        raise ValueError("Invalid thermal, spatial or integration parameters")
    theta = k * T * gap / (hbar * c)
    bath = np.pi**2 * theta**4 / 15
    x = 0.5 + fraction * ((np.arange(bins) + 0.5) / bins - 0.5)
    field = np.zeros(bins)
    normal = avg = bulk = 0.0
    for q, z, w in modes(theta, order, cut):
        e = np.exp(-2 * q)
        w = w / (2 * np.pi**2)
        loop = A = B = 0.0
        for r, t in scattering(q, z, gap, film, model, eta):
            L = mirror(r, t, e, left)
            R = L if left == right else mirror(r, t, e, right)
            m = L * R * e
            loop = loop - w * m / (1 - m)
            A = A + L / (1 - m)
            B = B + R / (1 - m)
        normal += np.sum(loop * q * q)
        bulk += np.sum(loop * z * z)
        fac = 0.5 * w * (q * q - z * z)
        avg += np.sum(
            fac
            * (A + B)
            * np.exp(-q * (1 - fraction))
            * (-np.expm1(-2 * q * fraction))
            / (2 * q * fraction)
        )
        # Sum over polar angle first at T=0.
        s = fac * A
        t = fac * B
        if not theta:
            s = s.sum(0)
            t = t.sum(0)
        for i, u in enumerate(x):
            field[i] += np.sum(s * np.exp(-2 * q * u) + t * np.exp(-2 * q * (1 - u)))
    U = bulk + avg + bath
    p = normal + bath / 3
    field += bulk + bath
    if not np.all(np.isfinite([U, p, *field])):
        raise ArithmeticError("Nonfinite stack")
    return {
        "boundary": U - bath,
        "bath": bath,
        "mean": U,
        "load": normal,
        "pz": p,
        "px": (U - p) / 2,
        "null_z": U + p,
        "null_x": (3 * U - p) / 2,
        "negative": np.maximum(-field, 0).mean(),
        "positive": np.maximum(field, 0).mean(),
        "occupied": (field < 0).mean(),
        "observed_error": field.mean() - U,
    }, field


def finite_stack(count, *args, **kw):
    """Per-gap fields, with reversal symmetry and both outer ends retained."""
    if count < 1:
        raise ValueError("Empty array")
    half = [
        gap_stress(*args, left=i + 1, right=count - i, **kw)
        for i in range((count + 1) // 2)
    ]
    return half + [(r, f[::-1]) for r, f in reversed(half[: count // 2])]
