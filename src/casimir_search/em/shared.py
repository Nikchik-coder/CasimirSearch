"""Vacuum cavities in one connected normal-metal host, positive frequencies."""

import numpy as np
from scipy.constants import c, hbar

from .bloch import modes, slopes, translations
from .cell_modes import thermal
from .films import dispersion
from .runtime import CPU


def void_ports(L, nm, d, z, w, material="Al"):
    """Match scalar wave amplitudes at one metal interface.
    Use tangential electric amplitudes in the exterior translation operator.
    """
    r = d / (2 * nm)
    length = nm * 1e-9
    km = (
        np.sqrt(z * z + dispersion(z, length, material)[0])
        if material is not None
        else z
    )
    z = z[:, None]
    ell = modes(L)[0]
    m = ell * (ell + 1)
    I, K, b, g = slopes(ell, z / 2)
    a, v = slopes(ell, km[:, None] / 2)[2:]
    u, j, H, G = slopes(ell, z * r)
    beta = u / j * K / I * np.exp(-2 * z * (0.5 - r))
    kernel = (
        3
        * w[:, None]
        * hbar
        * c
        / length**4
        / (8 * np.pi**2 * r**3)
        * beta
        * (H * H - m - (z * r) ** 2)
        / (H + G)
    )
    T = []
    W = []
    for y, ratio in ((1, 1), ((z / km[:, None]) ** 2, -v / a)):
        T.append(ratio * (y * a - b) / (b + y * v))
        W.append(kernel * ratio * y * (b + g) * (a + v) / (b + y * v) ** 2)
    return km, np.hstack(T), np.hstack(W)


def web_shift(nm, d, web, L, q, radius, N, cut):
    if not 0 < d < nm or web <= 0:
        raise ValueError("Check chamber and web")
    z, w, _ = thermal(nm, 300, cut, N)
    km, T, W = void_ports(L, nm, d, z, w)
    if T.min() < -1e-12 or T.max() > 1:
        raise ArithmeticError("Unexpected exterior response")
    terms = np.zeros((2, 2))
    trans = translations("FCC", L, 2 * L + 12, radius, q, km, 0.5, 1 + web / nm, CPU)
    for sl, U, err in trans:
        V = U * np.sqrt(T[sl, None, None, :])
        A = V * np.sqrt(T[sl, None, :, None])
        inv = np.linalg.inv(np.eye(A.shape[-1]) - A)
        for j, X in enumerate((V, V @ inv)):
            diag = (X * V.conj()).real.sum(-1).mean(1)
            terms[j] += (diag * W[sl]).reshape(len(diag), 2, -1).sum(axis=(0, 2))
    if not np.isfinite(terms).all():
        raise ArithmeticError("Invalid exterior response")
    return {
        "pair": terms[0].sum(),
        "TE": terms[1, 0],
        "TM": terms[1, 1],
        "shift": terms[1].sum(),
        "reciprocity": err,
        "min_mode": km.min(),
        "nearest_decay": np.exp(-km.min() * web / nm),
    }
