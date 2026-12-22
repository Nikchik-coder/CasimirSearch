"""Ordinary PEC dipole transfer and pulse shape, independent of the QED correction."""

import numpy as np
from scipy.constants import c
from scipy.optimize import minimize_scalar

from .ring_current import Panel

# Unit distance of the existing rotational current kernel is 100 nm.
TIME_FS = 1e8 / c


def vacuum(k, dist):
    """Transverse component of (k² I - grad grad) exp(-kr)/(4πr)."""
    return np.exp(-k * dist) * (1 + k * dist + (k * dist) ** 2) / (4 * np.pi * dist**3)


def detour(span_nm, d_nm):
    """Minimum extra distance for a signal touching a wall around a centered clear segment."""
    if span_nm <= 0 or d_nm <= 0:
        raise ValueError("Positive clearance and path required")
    return (2 * d_nm) ** 2 / (np.hypot(span_nm, 2 * d_nm) + span_nm)


def transmission(contour, z, q, degree, angles):
    """Axial dipoles polarized along x. Positive q and exp(-i omega t)."""
    z = np.asarray(z)
    if z.shape != (2,) or z[1] <= z[0] or q <= 0:
        raise ValueError("Choose ordered endpoints and a positive wavenumber")
    k = -1j * q
    p = Panel(contour, degree, angles, np)
    V, G, _ = p.assemble(k)
    a, _ = p.source(k, z)
    A = V + k * k * G
    sol = np.linalg.solve(A, a)
    rhs = a.T @ sol
    direct = vacuum(k, np.ptp(z) / 100)
    ratio = 1 - rhs[1, 0] / direct
    return (
        ratio,
        abs(rhs[0, 1] - rhs[1, 0]) / abs(direct),
        np.linalg.norm(A @ sol - a) / np.linalg.norm(a),
    )


def pulse(q, H, distance, carrier=6, sigma=0.6):
    """Gaussian source spectrum. Time relative to the geometrical vacuum path."""
    q, H = np.asarray(q), np.asarray(H)
    if np.any(np.diff(q) <= 0) or not np.allclose(np.diff(q), q[1] - q[0]):
        raise ValueError("Require uniform positive frequency increments")
    z = distance / 100
    direct = vacuum(-1j * q, z) * np.exp(-1j * q * z)
    weight = np.exp(-0.5 * ((q - carrier) / sigma) ** 2)
    weight[[0, -1]] *= 0.5
    spectrum = weight * direct * np.stack([np.ones_like(H), H])
    t = np.linspace(-12, 24, 1801)
    envelope = abs(spectrum @ np.exp(-1j * np.outer(q, t))) ** 2
    peaks = []
    for f, y in zip(spectrum, envelope, strict=True):
        i = int(y.argmax())
        if i in (0, len(t) - 1):
            raise ArithmeticError("Peak outside sampling window")

        def loss(u, field=f):
            return -(abs(field @ np.exp(-1j * q * u)) ** 2)

        peaks.append(
            minimize_scalar(
                loss,
                bounds=(t[i - 1], t[i + 1]),
                method="bounded",
                options={"xatol": 1e-11},
            ).x
        )
    ref = envelope[0].max()
    return {
        "vacuum_peak_fs": peaks[0] * TIME_FS,
        "wall_peak_fs": peaks[1] * TIME_FS,
        "shift_fs": (peaks[1] - peaks[0]) * TIME_FS,
        "peak_ratio": envelope[1].max() / ref,
    }, np.column_stack([t * TIME_FS, envelope.T / ref])


def guide_tail(t, a, b):
    """Regular part of inverse Laplace transform of exp(-a sqrt(s²+b²)).

    t and vacuum flight a have matching units, cutoff b has inverse time.
    The complete impulse also has a unit delta at a.
    """
    from scipy.special import j1

    t = np.asarray(t, dtype=float)
    if a <= 0 or b < 0:
        raise ValueError("Invalid guide")
    v = b * np.sqrt(np.maximum(0, (t - a) * (t + a)))
    ratio = np.divide(j1(v), v, out=np.full_like(v, 0.5), where=v > 0)
    return np.where(t >= a, -a * b * b * ratio, 0.0)
