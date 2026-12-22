"""Interior of a neutral concentric normal conductor, SI, radius coordinate r/R."""

from itertools import pairwise

import numpy as np
from numpy.polynomial.polynomial import polyval
from scipy.constants import c, hbar, k
from scipy.optimize import brentq

from .coated import regular
from .films import dispersion
from .interiors import unit_rule

NAMES = ("electric", "magnetic", "energy", "radial", "tangential", "null_r", "null_t")


def transfer(z, km, inv, R, S, modes):
    """For each harmonic propagate two polarizations from S inward to R."""
    x, y = km * R, km * S
    a, b = regular(x, modes), regular(y, modes)
    A, B = x, y
    P = np.exp(-2 * (y - x)) * np.divide(
        np.expm1(-2 * x), np.expm1(-2 * y), out=np.full_like(x, R / S), where=y > 0
    )
    for l in range(1, modes + 1):
        h, j = a.pop(), b.pop()
        P = P * (R / S) ** 2 * (l + j) / (l + h) * (l + B) / (l + A)
        A = l + x * x / (l + A)
        B = l + y * y / (l + B)
        yield h, j, A, B, P, np.array([np.ones_like(z), inv])


def weights(
    nm,
    t,
    T,
    modes,
    cut,
    material="Al",
    oxide=0.0,
    surface=None,
    cap=False,
    longitudinal=None,
):
    """pt and E correction coefficients in ascending powers of (r/R)^2.
    Material callback returns z² χ. Optional inner oxide callback returns ε.
    """
    if min(nm, t, T, modes, cut) <= 0 or oxide < 0 or (oxide and surface is None):
        raise ValueError("Check positive wall and field parameters")
    L = nm * 1e-9
    theta = k * T * L / (hbar * c)
    step = 2 * np.pi * theta
    z = np.arange(0, cut, step)
    if len(z) * modes > 3500000:
        raise ValueError("Split cold rules")
    x = z / 2
    R = 0.5 + oxide / nm
    S = R + t / nm
    change = material(z, L) if callable(material) else dispersion(z, L, material)[0]
    km = np.sqrt(z * z + change)
    inv = np.divide(z * z, km**2, out=np.zeros_like(z), where=z > 0)
    if longitudinal and (material != "Al" or cap):
        raise ValueError("Check film response")
    shifts = longitudinal(z, L, R, S, modes) if longitudinal else None
    films = [transfer(z, km, inv, R, S, modes)]
    if oxide:
        eps = surface(z, L)
        films.append(transfer(z, z * np.sqrt(eps), 1 / eps, 0.5, R, modes))
    b = regular(x, modes)
    g = x
    outer = z * S
    # Regular wave divided by its leading monomial. F0(x)=sinh(x)/x.
    norm = np.sinh(x[1:]) / x[1:]
    result = np.zeros((3, modes))
    pref = step / (8 * np.pi**2 * 0.5**3) * hbar * c / L**4
    for l in range(1, modes + 1):
        h = b.pop()
        g = l + x * x / (l + g)
        outer = l + (z * S) ** 2 / (l + outer)
        load = outer
        for i, layer in enumerate(films):
            H, J, A, B, P, y = next(layer)
            Z = P * (y * B - load) / (y * J + load)
            if cap and not i:
                Z[0, 1:] = -P[1:]
                Z[1, 1:] = (P * B / J)[1:]
            load = y * (A - H * Z) / (1 + Z)
            if not i and shifts:
                left, right, cross = next(shifts)
                eta = inv / (1 - P)
                left += eta * (A + H * P)
                right += eta * (J + B * P)
                cross += eta * np.sqrt(P * (A + H) * (J + B))
                load[1] = left - cross**2 / (right + outer)
        refl = (load - g) / (load + h)
        norm = norm * (2 * l + 1) / (l + h[1:])
        m = l * (l + 1)
        F = -pref * (2 * l + 1) * refl / (h + g)
        F[:, 0] *= 0.5
        F[:, 1:] /= norm**2
        # F_l^2 = 1F2(l+1 ; l+3/2,2l+2 ; x²).
        n = np.arange(1, modes - l + 1)
        ratio = (l + n) / (n * (l + 0.5 + n) * (2 * l + 1 + n))
        terms = np.empty((modes - l + 1, len(x)))
        terms[0] = 1
        np.multiply(ratio[:, None], x * x, out=terms[1:])
        np.cumprod(terms, axis=0, out=terms)
        result[:2, l - 1 :] += m * (F @ terms.T)
        result[2, l:] -= terms[:-1] @ (F.sum(0) * x * x)
    bath = np.pi**2 / 15 * theta**4 * hbar * c / L**4
    return result, bath


def coefficients(w, bath):
    te, tm, corr = w
    pt = te + tm
    a = 1 / np.arange(1, len(pt) + 1)
    pr = pt * a
    u = pr + 2 * pt
    E = tm * (2 + a) + corr
    values = np.array([E, u - E, u, pr, pt, u + pr, u + pt])
    values[:, 0] += bath * np.array([0.5, 0.5, 1, 1 / 3, 1 / 3, 4 / 3, 4 / 3])
    if not np.isfinite(values).all():
        raise ArithmeticError("Nonfinite field")
    return values


def field(*args, **kwargs):
    return coefficients(*weights(*args, **kwargs))


def at(series, r):
    return polyval(np.square(r), series.T)


def roots(series, stop):
    """Bracket sign changes, excluding tangencies. Return normalized radii."""
    x = np.linspace(0, stop, 161)
    y = at(series, x)
    return [
        brentq(lambda z: at(series, z), x[i], x[i + 1], xtol=1e-14)
        for i in np.flatnonzero((y[1:] < 0) != (y[:-1] < 0))
    ]


def clipped(radial, tangential):
    """Angular mean of max(-Tkk,0) for one fixed laboratory direction."""
    a, b = tangential, radial - tangential
    s = np.sqrt(np.clip(np.divide(-a, b, out=np.zeros_like(a), where=b != 0), 0, 1))
    part = s * (a + b * s * s / 3)
    full = a + b / 3
    return np.where(b > 0, -part, np.where(b < 0, part - full, np.maximum(-full, 0)))


def integrals(series, stop, order=24):
    """Ball-volume normalized integrals, before chamber/device fill fraction."""
    if not 0 < stop < 1:
        raise ValueError("Target must be strictly inside")
    cuts = sorted({0.0, stop, *(r for j in (2, 5, 6) for r in roots(series[j], stop))})
    x, w = unit_rule(order)
    r = np.array([lo + x * (hi - lo) for lo, hi in pairwise(cuts)])
    measure = 3 * w * r**2 * np.diff(cuts)[:, None]
    E, M, u, pr, pt, nr, nt = at(series, r)
    neg = clipped(nr, nt)
    return {
        "negative": (measure * np.maximum(-u, 0)).sum(),
        "positive": (measure * np.maximum(u, 0)).sum(),
        "null_negative": (measure * neg).sum(),
        "null_positive": (measure * (neg + u + (pr + 2 * pt) / 3)).sum(),
        "electric": (measure * E).sum(),
        "magnetic": (measure * M).sum(),
        "fraction": measure[u < 0].sum(),
        "signed": 3 * stop**3 * at(series[3], stop),
    }


def project(nm, t, gap, values, lattice="FCC", oxide=0.0):
    """mJ per m³, μJ per kg. Chamber diameter inside any inner oxide layer."""
    if nm <= 0 or t <= 0 or gap < 0 or oxide < 0:
        raise ValueError("Invalid device")
    inner = nm + 2 * oxide
    outer = inner + 2 * t
    ratio = {"FCC": np.sqrt(2), "HCP": np.sqrt(2), "BCC": 3 * np.sqrt(3) / 4, "SC": 1}[
        lattice
    ]
    fill = np.pi / 6 * ratio * (nm / (outer + gap)) ** 3
    mass = fill * (2700 * (outer**3 - inner**3) + 3200 * (inner**3 - nm**3)) / nm**3
    return {
        "fill": fill,
        "kg_m3": mass,
        "energy": 1e3 * fill * values["negative"],
        "nec": 1e3 * fill * values["null_negative"],
        "specific": 1e6 * fill * values["negative"] / mass,
        "positive": 1e3 * fill * values["positive"],
        "positive_nec": 1e3 * fill * values["null_positive"],
        "net": 1e3 * fill * values["signed"],
        "electric": 1e3 * fill * values["electric"],
        "magnetic": 1e3 * fill * values["magnetic"],
        "negative_fraction": fill * values["fraction"],
    }
