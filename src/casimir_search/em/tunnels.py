"""Smooth axial bores and sign-resolved complete-ray metrics, widths in nm."""

from itertools import pairwise

import numpy as np
from scipy.interpolate import BSpline, PchipInterpolator
from scipy.optimize import brentq

from .passage import Section, bath, solve

D = 40.0
OUTER = 215.0
SCALES = (2, 4, 8, 16, 32, 64, 128, 256)
FAMILIES = ("straight", "flare", "cosine", "drift", "waist", "spline", "waves", "ramp")


def bore(name, t):
    """Normalized axial coordinate from zero to one. No internal partitions."""
    t = np.asarray(t)
    if name.startswith("ripple_"):
        _, count, eps = name.split("_")
        e = float(eps)
        if not (int(count) >= 1 and 0 <= e <= 0.1):
            raise ValueError("Invalid ripple")
        return D * (1 - e * np.cos(2 * np.pi * int(count) * t)) / (1 - e)
    if name == "straight":
        return np.full_like(t, D, dtype=float)
    if name == "waist":
        return D + 115 * (2 * t - 1) ** 2
    if name == "cosine":
        return D + 115 * np.sin(np.pi * t) ** 2
    if name == "flare":
        return D + 115 * 4 * t * (1 - t)
    if name == "ramp":
        return D + 115 * t * t * (3 - 2 * t)
    if name == "waves":
        return D + 115 * np.sin(2 * np.pi * t) ** 2
    if name == "drift":
        return D + 115 * np.sin(np.pi * t) ** 2 * (1 + 0.55 * np.sin(2 * np.pi * t))
    x = (
        [40, 117, 185, 158, 188, 128, 40]
        if name == "spline"
        else list(map(float, name.split("_")))
    )
    if len(x) != 7 or min(x) != D or max(x) > 196 or min(x[0], x[-1]) != D:
        raise ValueError("The spline needs one port at the clearance radius")
    return BSpline(np.r_[np.zeros(4), 0.25, 0.5, 0.75, np.ones(4)], x, 3)(t)


def split(z, f, length, exact=None):
    """Separate signed and clipped measures. Distances from the strongest interval."""
    z = np.asarray(z)
    p = PchipInterpolator(z, f)
    b = length * 0.5
    roots = p.roots(extrapolate=False)
    root = roots[np.isfinite(roots)]

    def integral(a, c):
        return float(p.integrate(a, c))

    segments = np.unique(np.r_[z[0], -b, b, z[-1], root])
    pos = []
    neg = []
    inside = []
    for a, c in pairwise(segments):
        value = integral(a, c)
        if value < 0:
            neg.append((a, c, -value))
            if a >= -b and c <= b:
                inside.append((a, c, -value))
        elif value > 0:
            pos.append((a, c, value))
    negative = sum(s[2] for s in neg)
    left, right = (
        exact if exact is not None else (integral(z[0], -b), integral(b, z[-1]))
    )
    body = integral(-b, b)
    complete = body + left + right
    positive = complete + negative
    # Charge all exterior and all positive mass within one clearance of either mouth to ends.
    border = max(0.0, b - D)

    def plus(l, r):
        return sum(
            integral(max(a, l), min(c, r)) for a, c, _ in pos if max(a, l) < min(c, r)
        )

    middle = plus(-border, border)
    between = plus(inside[0][1], inside[-1][0]) if len(inside) > 1 else 0.0
    longest = max((c - a for a, c, _ in inside), default=0.0)
    lo, hi, amount = max(inside, key=lambda t: t[2], default=(0.0, 0.0, 0.0))

    def reach(goal):
        if not amount:
            return None

        def balance(d):
            return plus(max(z[0], lo - d), min(z[-1], hi + d)) - goal

        if balance(np.ptp(z)) < 0:
            return None
        return brentq(balance, 0, np.ptp(z))

    v = f[abs(z) <= b + 1.0e-7]
    band = f[abs(z) <= b / 2]
    return {
        "local": v.min(),
        "center": float(p(0)),
        "half": max(0.0, -band.max()),
        "longest": longest,
        "span": hi - lo,
        "avg": amount / (hi - lo) if amount else 0.0,
        "amount": amount,
        "lo": lo,
        "hi": hi,
        "negative": negative,
        "positive": positive,
        "complete": complete,
        "ratio": positive / negative if negative > 1e-5 else None,
        "body": body,
        "left": left,
        "right": right,
        "end_share": (positive - middle) / positive if positive > 0 else None,
        "between": between,
        "intervals": len(inside),
        "repay": reach(amount),
        "median": reach(sum(v[2] for v in pos) * 0.5),
        "tail_change": complete - integral(z[0], z[-1]),
    }


def grid_case(name, scale, q, metal="Al", T=0, oxide=0):
    length = D * scale
    dr, n, cap, outer = [
        (12, 14, 146, 1600),
        (8, 21, 234, 2300),
        (5, 29, 334, 3200),
        (3.5, 32, 380, 3600),
    ][q]
    r = np.linspace(0, OUTER, round(OUTER / dr) + 1)
    r[np.argmin(abs(r - D))] = D
    while r[-1] < outer:
        r = np.r_[r, r[-1] + dr + 0.35 * (r[-1] - OUTER)]
    # Cluster layers near the ends of the guide as it grows.
    u = np.linspace(
        0, 1, 1 + 2 * min(cap // 2, max(12, int(np.ceil(length / (2 * dr)))))
    )
    if length > 1000:
        u = 0.5 - 0.5 * np.cos(np.pi * u)
    z = length * (u - 0.5)
    a = bore(name, (u[1:] + u[:-1]) / 2) + oxide
    profile = np.diff(z), a, np.full_like(a, OUTER - oxide)
    outside = np.geomspace(0.5, 6000, 80)
    f, tails = solve(
        Section(r, 1), profile, n, 23, 1, T, metal, outside=outside, oxide=oxide
    )
    z = np.r_[-outside[::-1] - length / 2, z, outside + length / 2]
    f = f[:, 0, 0]
    row = record(name, scale, q, metal, T, oxide, z, f, tails[:, 0])
    return row, np.column_stack([z, f])


def record(name, scale, q, metal, T, oxide, z, f, tails=None):
    length = D * scale
    s = split(z, f, length, tails)
    add = 4 * bath(T) / 3
    return dict(
        name=name,
        scale=scale,
        q=q,
        metal=metal,
        T=T,
        oxide=oxide,
        **s,
        bath=add,
        physical_body=s["body"] + length * add,
        physical_min=s["local"] + add,
    )
