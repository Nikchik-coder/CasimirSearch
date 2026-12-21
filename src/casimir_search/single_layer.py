"""Alternative single-layer integral on the physical surface, with finite differences in z."""

import numpy as np
from scipy.linalg import solve
from scipy.spatial.distance import cdist
from scipy.special import elliprf, roots_legendre


def nystrom(bodies, points, weights, n=120, nf=20, limit=12.0, step=0.002):
    centers, axes = bodies
    # Equal weight in solid angle on the unit sphere before stretching.
    j = np.arange(n, dtype=float) + 0.5
    az = j * np.pi * (np.sqrt(5) - 1)
    z = 2 * j / n - 1
    rad = np.sqrt(1 - z * z)
    u = np.stack([rad * np.sin(az), rad * np.cos(az), z], axis=-1)
    X = (centers[:, None] + u @ axes).reshape(-1, 3)
    D = cdist(X, X)
    np.fill_diagonal(D, np.inf)
    # Exact constant-density Laplace term on each stretched unit sphere.
    diag = np.empty(len(X))
    for k, A in enumerate(axes):
        idx = slice(k * n, (k + 1) * n)
        diag[idx] = (
            elliprf(*np.sum(A * A, axis=1)) - np.sum(1 / D[idx, idx], axis=1) / n
        )
    shift = np.array([0.0, 0.0, step])
    p = np.vstack([points - shift, points, points + shift])
    R = cdist(X, p)
    nodes, ws = roots_legendre(nf)
    result = np.zeros(2)
    for f, w in zip((nodes + 1) * limit / 2, ws * limit / 2):
        B = np.exp(-f * D) / (n * D)
        np.fill_diagonal(B, diag - f / n)
        H = np.exp(-f * R) / (4 * np.pi * R)
        charge = solve(B, H, assume_a="pos", check_finite=False)
        # Diagonal of -G_sc, and z,z' mixed derivative by symmetric differencing.
        a, b, c = np.split((4 * np.pi / n) * (H * charge).sum(0), 3)
        delta = np.split(H, 3, axis=1)
        dens = np.split(charge, 3, axis=1)
        mixed = (
            (4 * np.pi / n)
            * ((delta[2] - delta[0]) * (dens[2] - dens[0])).sum(0)
            / (4 * step * step)
        )
        minimal = weights @ (f * f * b - mixed)
        conf = minimal + weights @ (a - 2 * b + c) / (6 * step * step)
        result += w / np.pi * np.array([minimal, conf])
    return result
