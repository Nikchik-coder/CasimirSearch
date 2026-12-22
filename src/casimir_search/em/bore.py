"""Axisymmetric vacuum passages. Distances in nm and scores in SI."""

from itertools import pairwise

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

from .passage import Section, bath, solve


def shape(name, hole, z):
    a = hole / 2
    t = z / 184.5
    b = np.full_like(z, 215.0)
    if name == "sphere":
        r = np.sqrt(np.maximum(0, 167.5**2 - z**2))
    elif name == "tube":
        r = 0 * z
    elif name == "wave":
        r = a + (167.5 - a) * np.cos(np.pi * t / 2) ** 2
    elif name == "skew":
        r = a + (167.5 - a) * np.cos(np.pi * t / 2) ** 2 * (
            1 + 0.45 * np.sin(np.pi * t)
        )
    elif name in ("plate", "rings"):
        b[:] = 420 if name == "plate" else 140
        r = np.where(abs(z) < 135, b, a)
    elif name == "torus":
        x = np.sqrt(np.maximum(0, 42**2 - (abs(z) - 130) ** 2))
        r = a + 42 - x
        b = a + 42 + x
    else:
        controls = np.array(list(map(float, name.split("_"))))
        u = np.linspace(-1, 1, len(controls))
        r = CubicSpline(u, controls, bc_type="periodic")(t)
    return np.minimum(b, np.maximum(r, a)), b


def mesh(name, hole, level):
    # Radial grid stretched only beyond the material, independent z resolution.
    dr, dz, R, n = [
        (13, 16, 1200, 12),
        (9, 10, 1700, 18),
        (6, 6, 2400, 26),
        (4, 4, 3200, 34),
        (2.8, 2.8, 3400, 32),
    ][level]
    half = np.linspace(0, 184.5, int(np.ceil(184.5 / dz)) + 1)
    if name in ("rings", "plate", "torus"):
        for z in [135] if name != "torus" else [88, 172]:
            half[np.argmin(abs(half - z))] = z
    z = np.r_[-half[:0:-1], half]
    inner, outer = shape(name, hole, (z[1:] + z[:-1]) / 2)
    boundary = 420 if name == "plate" else 215
    r = np.linspace(0, boundary, 1 + int(np.ceil(boundary / dr)))
    for a in [hole / 2, 140 if name == "rings" else 0]:
        if a:
            r[np.argmin(abs(r - a))] = a
    while r[-1] < R:
        r = np.r_[r, r[-1] + dr + 0.32 * (r[-1] - boundary)]
    return r, (np.diff(z), inner, outer), n


def raygrid(profile, count, outside):
    h = np.tile(profile[0], count)
    z = np.r_[0, h.cumsum()] - h.sum() / 2
    return np.r_[z[0] - outside[::-1], z, z[-1] + outside]


def scores(z, f, length, tails):
    p = PchipInterpolator(z, f)
    b = length / 2
    x = p.roots(extrapolate=False)
    x = np.unique(np.r_[z[0], x[np.isfinite(x)], z[-1]])
    neg = longest = 0
    for a, c in pairwise(x):
        if p((c + a) / 2) < 0:
            neg -= p.integrate(a, c)
            longest = max(longest, min(c, b) - max(a, -b))
    path = p.integrate(-b, b)
    total = path + sum(tails)
    return {
        "local": f[abs(z) <= b + 1e-8].min(),
        "center": p(0).item(),
        "negative": neg,
        "positive": total + neg,
        "longest": longest,
        "window": p.integrate(-50, 50) / 100,
        "path": path,
        "left": tails[0],
        "right": tails[1],
        "complete": total,
        "closure": total - p.integrate(z[0], z[-1]),
    }


def experiment(name, hole, level, count=1, T=0, metal="Al", oxide=0, shift=0):
    r, profile, n = mesh(name, hole, level)
    outside = np.geomspace(1, 3600, 42 + 12 * level)
    z = raygrid(profile, count, outside)
    field, tails = solve(
        Section(r, 1),
        profile,
        n,
        max(10, 1740 / hole),
        count,
        T,
        metal,
        outside=outside,
        oxide=oxide,
        shift=shift,
    )
    f = field[:, 0, 0]
    row = scores(z, f, 369 * count, tails[:, 0])
    h, a, b = profile
    row.update(
        name=name,
        hole=hole,
        q=level,
        N=count,
        T=T,
        metal=metal,
        oxide=oxide,
        shift=shift,
        volume=np.pi * h @ (b * b - a * a),
        bath=4 * bath(T) / 3,
        physical=row["path"] + 369 * count * 4 * bath(T) / 3,
    )
    return row, np.stack([z, f], axis=1)
