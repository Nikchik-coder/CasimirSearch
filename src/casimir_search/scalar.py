"""Dirichlet scalar null stress via the method of fundamental solutions."""

import numpy as np

from .backends import DenseBackend
from .collocation import nodes
from .quadrature import rule

PI = np.pi


def solve_stress(
    bodies,
    points,
    n=32,
    nf=18,
    limit=16.0,
    eta=0.60,
    rot=0,
    *,
    backend: DenseBackend,
    improved=False,
    mesh=nodes,
):
    """Minimal Tkk or columns (minimal, conformal). Outside the solid bodies only."""
    xp = backend.arrays
    P = np.asarray(points, dtype=np.float64)
    if P.ndim != 2 or P.shape[1] != 3 or not np.isfinite(P).all():
        raise ValueError("Probes must be finite 3D points")
    X, Y = mesh(bodies, P, n, eta, rot)
    X, Y, P = map(xp.asarray, (X, Y, P))
    D = backend.distance(X, Y)
    r = backend.distance(xp.concatenate([Y, X]), P)
    cos = (xp.concatenate([Y[:, 2], X[:, 2]])[:, None] - P[:, 2]) / r
    L = len(X)
    k = len(P)
    res = xp.zeros(k, dtype=xp.float64)
    change = xp.zeros_like(res)
    with backend.error_context():
        for f, w in zip(*rule(nf, 0.0, limit)):
            # Use kernels without 4*pi and restore the net normalization once.
            M = xp.exp(-f * D) / D
            g = xp.exp(-f * r) / r
            H = f + 1 / r
            gp = g * H * cos
            components = [g, gp]
            if improved:
                components.append(
                    g * ((H * H + 1 / r**2) * cos * cos - H * (1 - cos * cos) / r)
                )
            rhs = xp.concatenate([item[L:] for item in components], axis=1)
            ans = backend.solve(M, rhs)

            def bil(i, j, components=components, ans=ans):
                return xp.sum(components[i][:L] * ans[:, j * k : (j + 1) * k], axis=0)

            grad = bil(1, 1)
            res += w * (f * f * bil(0, 0) - grad)
            if improved:
                change += w * (bil(2, 0) + bil(0, 2) + 2 * grad) / 6
    out = (xp.stack([res, res + change], axis=1) if improved else res) / (4 * PI**2)
    out = backend.to_host(out)
    if not np.all(np.isfinite(out)):
        raise FloatingPointError("Non-finite stress")
    return out
