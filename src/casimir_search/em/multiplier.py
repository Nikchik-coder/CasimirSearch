"""PEC boundary-data comparison between magnetic and electric point probes."""

import numpy as np


def norm(v):
    """Same-frequency multiplication bound for v = k times distance."""
    if np.any(np.asarray(v) < 0):
        raise ValueError("Nonnegative argument required")
    return 0.5 * (1 + v) / (1 + v + v * v) * (1 + np.sqrt(9 + 4 * v * v))


def cross(v, c):
    """Upper bound for ||M|| from k=c*lambda to lambda, 0<c<1.

    Freeze the radial factor inside the empty ball. On each exterior
    interval majorize the diagonal and derivative of the multiplier.
    Only the floating point evaluation of this formula is approximate.
    """
    if not 0 < c < 1 or np.any(v < 0) or np.any(v > 80):
        raise ValueError("Unsupported frequency pair")
    # C <= t * ||[[v, max(2, 1 + (1-c)*v + 2)], [0,v]]||.
    # Refine the estimate on finite intervals using the exact diagonal block.
    d = 1 - c
    lo = np.arange(0.0, max(90.0, 30 / d), 0.04)
    hi = lo + 0.04
    y = c * lo
    t = (1 + hi) * np.exp(-d * lo) / (1 + y + y * y)

    # s/t = 1 + v/(1+v) - (1-c)*v - H(c*v), H increasing.
    def H(z):
        return z * (1 + 2 * z) / (1 + z + z * z)

    lower = 1 + lo / (1 + lo) - d * hi - H(c * hi)
    upper = 1 + hi / (1 + hi) - d * lo - H(c * lo)
    s = np.maximum(1, np.maximum(upper, -lower))
    # Replace the smaller curl diagonal by v*t. Freezing t gives s=1 inside.
    bounds = 0.5 * t * (s + np.sqrt(s * s + 4 * (hi * hi + 2)))
    # On the remaining ray t<=2 exp(-d*v)/(c²*v), s<=3+d*v.
    tail = 12 * np.exp(-d * hi[-1]) / c**2
    table = np.maximum.accumulate(np.r_[bounds, tail][::-1])[::-1]
    return table[np.maximum(0, np.searchsorted(lo, v) - 1)]


class Comparison:
    def __init__(self, points, weights, side, runtime):
        self.xp = runtime.xp
        self.rows = []
        self.clearance = 0.35 + side / 2 - np.max(abs(points), axis=1)
        self.w = self.xp.repeat(self.xp.sqrt(self.xp.asarray(weights)), 6)
        self.names = [
            "k",
            "weight",
            "E",
            "B",
            "clipped",
            "skew",
            "old",
            "uniform",
            "pointwise",
            "spectral",
            "c95",
            "c85",
            "c70",
        ]

    def add(self, k, w, matrix):
        xp = self.xp
        g = matrix * self.w[:, None] * self.w[None, :]
        h = (g + g.T) * 0.5
        lam, b = xp.linalg.eigh(h)
        a = b * xp.sqrt(xp.maximum(lam, 0))
        v = k * self.clearance
        ratio = norm(v) ** -2
        e, m = xp.diag(h).reshape(-1, 2, 3).sum(2).T
        magnetic = xp.sum(m)

        def spec(t):
            signs = xp.asarray(
                np.column_stack([np.full(len(v), t), -1 + (1 - t) * ratio])
                .ravel()
                .repeat(3)
            )
            return float(
                xp.minimum(0, xp.linalg.eigvalsh(a.T @ (signs[:, None] * a))).sum()
            )

        def cost(alpha):
            return float(xp.minimum(0, xp.asarray(alpha) - 1) @ m)

        base = spec(1.0)
        local = cost(ratio)
        best = max(base, local, *(spec(t) for t in (0.05, 0.25, 0.5)))
        self.rows.append(
            [
                float(k),
                float(w),
                float(e.sum()),
                -float(magnetic),
                float(-xp.minimum(0, lam).sum()),
                float(xp.linalg.norm(h - g)),
                base,
                float(magnetic) * (norm(0.35 * k) ** -2 - 1),
                local,
                best,
                *[cost(c / cross(v, c) ** 2) for c in (0.95, 0.85, 0.7)],
            ]
        )
