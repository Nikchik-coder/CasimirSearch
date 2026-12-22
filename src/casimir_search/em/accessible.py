"""Weighted vacuum scores with a specified, finite observation mask."""

import numpy as np
from scipy.constants import c, hbar


def measure(rho, weight):
    u, w = np.asarray(rho, float), np.asarray(weight, float)
    if (
        u.ndim != 1
        or u.shape != w.shape
        or not np.isfinite(u + w).all()
        or np.any(w < 0)
        or not w.sum() > 0
    ):
        raise ValueError("Require finite samples and physical volume weights")
    vol = w.sum()
    mean = w @ u / vol
    positive = w @ np.maximum(0, u)
    negative = w @ np.maximum(0, -u)
    return {
        "volume": float(vol),
        "mean": float(mean),
        "negative": float(negative),
        "positive": float(positive),
        "signed": float(w @ u),
        "ratio": float(negative / positive) if positive else None,
        "occupied": float(w @ (u < 0)),
        "peak": float(u[w > 0].min()),
        "std": float(np.sqrt(w @ ((u - mean) ** 2) / vol)),
    }


def survival(rho, weight, thresholds):
    """Strict J3(t). Pass sorted unique negative magnitudes for the whole step curve."""
    measure(rho, weight)
    t = np.asarray(thresholds, float)
    if np.any(t < 0) or not np.isfinite(t).all():
        raise ValueError("Thresholds are nonnegative magnitudes")
    i = np.argsort(rho)
    return np.r_[0, np.cumsum(np.asarray(weight)[i])][
        np.searchsorted(np.asarray(rho)[i], -t)
    ]


def stress_scores(tensor, w, *, octant=False):
    t = np.asarray(tensor, float)
    if t.shape != (len(w), 4, 4) or not np.all(np.isfinite(t)):
        raise ValueError("Expected finite static stress")
    u = t[:, 0, 0]
    p = t[:, 1:, 1:]
    np.testing.assert_allclose(p.trace(axis1=1, axis2=2), u, atol=2e-8, rtol=1e-9)
    out = measure(u, w)
    for name, q in [
        ("z", u + p[:, 2, 2]),
        ("best_local", u + np.linalg.eigvalsh(p)[:, 0]),
    ]:
        v = measure(q, w)
        out.update({name + "_" + k: v[k] for k in ("mean", "negative", "occupied")})
    averaged = np.average(p, axis=0, weights=w)
    for i, x in enumerate(
        np.sort(np.diag(averaged)) if octant else np.linalg.eigvalsh(averaged)
    ):
        out[f"pressure{i}"] = float(x)
    return out


def physical(mean, negative, length):
    if not np.isfinite([mean, negative, length]).all() or length <= 0 or negative < 0:
        raise ValueError("Positive length and nonnegative magnitude required")
    energy = hbar * c * negative / length
    return {
        "J_m3": mean * hbar * c / length**4,
        "negative_J": energy,
        "equiv_kg": energy / c**2,
    }


def pec_floor(distance):
    """Conservative neutral zero-temperature PEC floor at a guaranteed distance.

    See research/electromagnetic/CLEARANCE.md and clearance-01/bound.csv.
    This is a rejection test only. Passing it cannot establish convergence.
    """
    d = np.asarray(distance, float)
    if not np.isfinite(d).all() or np.any(d <= 0):
        raise ValueError("A positive certified clearance is required")
    return -0.068022183815 / d**4
