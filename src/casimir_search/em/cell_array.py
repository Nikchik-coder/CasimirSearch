"""Coupled non-spherical shells with arbitrary mode conversion."""

from functools import partial

import numpy as np
from scipy.constants import c, hbar, k

from .bloch import modes, slopes, translations
from .cell_modes import Galerkin
from .device_geometry import free, support
from .films import dispersion
from .runtime import CPU


def ports(nm, t, d, basis, L, z, step):
    ell = modes(basis.L)[0]
    m = len(ell)
    idx = np.flatnonzero(ell <= L)
    idx = np.r_[idx, m + idx]
    length = nm * 1e-9
    km = np.sqrt(z * z + dispersion(z, length, "Al")[0])
    S = 0.5 + t / nm
    r = d / (2 * nm)
    R, B, T = basis.match(z, km, S, ports=True)
    I, K, _, _ = slopes(ell, z * 0.5)
    j, h, a, v = slopes(ell, z * S)
    u, w, H, G = slopes(ell, z * r)
    beta = u / w * K / I * np.exp(-2 * z * (0.5 - r))
    kernel = (
        3
        * step
        * hbar
        * c
        / length**4
        / (8 * np.pi**2 * r**3)
        * beta
        * (H * H - ell * (ell + 1) - (z * r) ** 2)
        / (H + G)
    )
    D = np.sqrt(np.r_[(z * S) ** 2 / (a + v), a * v / (a + v)])
    inc = j / I * np.sqrt(0.5 / S) * np.exp(z * (S - 0.5))
    out = h / K * np.sqrt(0.5 / S) * np.exp(z * (0.5 - S))
    si = (np.r_[inc, inc * a / (z * S)] / D)[idx]
    so = (np.r_[out, -out * v / (z * S)] / D)[idx]
    scatter = T[np.ix_(idx, idx)] * so[:, None] / si
    weights = (B[idx] * np.tile(kernel, 2)) @ R[:, idx] * so[:, None] / si
    return scatter, weights


def array_shift(nm, t, d, a, b, M, L, q, radius, cut):
    pitch = (support(a, b) * (nm + 2 * t) + 50) / nm
    basis = Galerkin(partial(free, a=a, b=b, c=0), M, 2 * M + 2, CPU)
    step = 2 * np.pi * k * 300 * nm * 1e-9 / (hbar * c)
    z = np.arange(step, cut, step)
    T, W = map(
        np.stack, zip(*(ports(nm, t, d, basis, L, f, step) for f in z), strict=True)
    )
    shifts = np.zeros(2)
    for sl, U, err in translations(
        "FCC", L, 2 * L + 10, radius, q, z, 0.5 + t / nm, pitch, CPU
    ):
        prod = T[sl, None] @ U
        eye = np.eye(U.shape[-1])
        for j, H in enumerate([prod, np.linalg.solve(eye - prod, prod)]):
            shifts[j] += np.einsum("bij,bji->", W[sl], (U @ H).mean(1).real)
    if not np.isfinite(shifts).all():
        raise ArithmeticError("Invalid response")
    return {
        "pitch": pitch * nm,
        "pair": shifts[0],
        "change": shifts[1],
        "reciprocity": err,
        "defect_T": np.max(abs(T - T.transpose(0, 2, 1))),
        "defect_W": np.max(abs(W - W.transpose(0, 2, 1))),
        "mJ_change": shifts[1] * 1e3 * np.sqrt(2) * np.pi / 6 * (d / (nm * pitch)) ** 3,
    }
