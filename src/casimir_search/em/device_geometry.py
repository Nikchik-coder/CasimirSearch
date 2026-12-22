"""Candidate homothetic voids, assigned repeat volume per chamber in D³."""

from functools import lru_cache, partial
from itertools import product

import numpy as np
from scipy.optimize import brentq

from .cells import fan, motif, planes, vertices, volume


def sample():
    j = np.arange(16000) + 0.5
    u = 1 - j / 8000
    a = j * 2.399963229728653
    return np.column_stack(
        [np.sqrt(1 - u * u) * np.cos(a), np.sqrt(1 - u * u) * np.sin(a), u]
    )


def sphere(p):
    return np.full(len(p), 0.5)


def power(p, faces, power):
    x = np.maximum(p @ faces.T, 0.0)
    return 1 / (np.sum(x**power, axis=1) ** (1 / power) if power else np.max(x, axis=1))


def warped(p, center, w):
    """Weighted A15 partition. Bow the A-B interface, leaving like-like facets planar."""
    vec, bias, other = centers(center)
    proj = p @ vec.T
    # (a_i-a_j) r² + 2 a_j p.v r - a_j |v|² - w_i + w_j = 0.
    a = bias - other
    b = proj * other
    c = other * (vec**2).sum(1) + w * (bias - other) / 0.15
    inv = (b + np.sqrt(np.maximum(0, b * b + a * c))) / c
    inv = np.where(b * b + a * c < 0, 0, inv)
    return 2 / np.max(inv, axis=1)


@lru_cache(None)
def centers(i):
    sites = np.array([p for p, v in motif("a15")[1]])
    shifts = np.array(list(product(range(-1, 2), repeat=3)))
    d = (sites[None, :, :] + shifts[:, None, :] - sites[i]).reshape(-1, 3)
    weights = np.where(np.arange(len(d)) % 8 < 2, 1.15, 1.0)
    keep = (np.linalg.norm(d, axis=1) > 0.01) & (np.linalg.norm(d, axis=1) < 0.95)
    return d[keep], 1.15 if not i else 1.0, weights[keep]


@lru_cache(None)
def offset():
    p = sample()
    directions = p
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    return brentq(
        lambda w: np.mean(
            warped(directions, 0, w) ** 3 - warped(directions, 2, w) ** 3
        ),
        -0.04,
        0.04,
    )


def free(p, a, b, c):
    x, y, z = p.T
    return 0.5 * (
        1
        + a * (x**4 + y**4 + z**4 - 0.6)
        + b * (x * x * y * y * z * z * 27 - 0.25)
        + c * (z * z - 1 / 3)
    )


@lru_cache(maxsize=60)
def geometry(name, params):
    if name == "sphere":
        return sphere, 1 / np.sqrt(2)
    if name.startswith("wp"):
        return partial(warped, center=int(name[-1]), w=offset()), 1.0
    v = vertices("rhombic-dodecahedron" if name == "free" else name)
    eq = planes(v)
    faces = eq[:, :3] / -eq[:, 3:4]
    if name == "free":
        # Sampled envelope estimate with a numerical packing margin.
        a, b, c = params
        p = sample()
        f = partial(free, a=a, b=b, c=c)
        ratio = (p @ faces.T).max(1) * f(p)
        return f, volume(fan(v)) * (ratio.max() + 0.002) ** 3
    return partial(power, faces=faces, power=params[0]), volume(fan(v))


def support(a, b):
    """Maximum scaled extent along the FCC contacts for a cubic-symmetric family."""
    from numpy.polynomial import Polynomial

    if not (0 <= a <= 0.18 and 0 <= b <= 0.13):
        raise ValueError("Check monotone product range")
    s = Polynomial([0, 1])
    f = 1 + a * (s * s / 2 + (1 - s) ** 2 - 0.6) + b * (27 * s * s * (1 - s) / 4 - 0.25)
    critical = (f + 2 * s * f.deriv()).roots()
    x = np.array(
        [1.0, *(r.real for r in critical if abs(r.imag) < 1e-10 and 0 < r.real < 1)]
    )
    return float(np.max(f(x) * np.sqrt(x)))
