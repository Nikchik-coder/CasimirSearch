"""Equal-volume convex targets, support planes and normalized cubature."""

import numpy as np

from .radial import unit

ASPECTS = {
    "ball": (1.0, 1.0, 1.0),
    "ellipsoid": (2.0, 1.0, 0.75),
    "rod": (2.0, 1.0, 1.0),
    "slab": (2.0, 2.0, 1.0),
    "cylinder": (1.0, 1.0, 1.0),
}


def axes(s):
    v = np.array((10.0, 1.0, 1.0) if s.target == "needle" else ASPECTS[s.target])
    c = {"rod": 8, "slab": 8, "cylinder": 2 * np.pi}.get(s.target, 4 * np.pi / 3)
    return v * s.side / np.cbrt(c * np.prod(v))


def offset(u, s, h=0.35):
    """Point and supporting unit normal of target + h ball, along unit rays."""
    a = axes(s)
    if s.target in ("ball", "ellipsoid", "needle"):
        # Projection q_i=a_i² x_i/(a_i²+lambda). Enforce ||x-q||=h and q on ellipsoid.
        lo, hi = np.full(len(u), h * a.min()), np.full(len(u), h * a.max())
        for _ in range(45 if lo[0] != hi[0] else 0):
            mid = (lo + hi) * 0.5
            z = u / (a * a + mid[:, None])
            large = np.sum((mid[:, None] * z) ** 2, axis=1) > h * h * np.sum(
                (a * z) ** 2, axis=1
            )
            lo, hi = np.where(large, lo, mid), np.where(large, mid, hi)
        z = u / (a * a + lo[:, None])
        return u / np.linalg.norm(z * a, axis=1)[:, None], unit(z)
    cyl = s.target == "cylinder"

    def diff(x):
        d = x - np.clip(x, -a, a)
        if cyl:
            r = np.linalg.norm(x[:, :2], axis=1)
            d[:, :2] = (
                x[:, :2] * np.maximum(0.0, 1.0 - a[0] / np.maximum(r, 1e-20))[:, None]
            )
        return d

    lo, hi = np.zeros(len(u)), np.full(len(u), h + np.linalg.norm(a))
    for _ in range(48):
        mid = (lo + hi) * 0.5
        large = np.linalg.norm(diff(u * mid[:, None]), axis=1) > h
        lo, hi = np.where(large, lo, mid), np.where(large, mid, hi)
    x = u * hi[:, None]
    return x, unit(diff(x))


def support(s, n):
    a = axes(s)
    if s.target == "cylinder":
        return a[0] * np.linalg.norm(n[:, :2], axis=1) + a[2] * abs(n[:, 2])
    if s.target in ("rod", "slab"):
        return (a * abs(n)).sum(1)
    return np.linalg.norm(a * n, axis=1)


def certificate(mesh, s, reference=None):
    """A fixed supporting plane for each whole triangle. Conservative for curved targets."""
    _, n = offset(unit((mesh if reference is None else reference).mean(1)), s)
    span = np.einsum("ni,nji->nj", n, mesh).min(1)
    d = support(s, n)
    if np.any(span <= d):
        raise ValueError("Unseparated target")

    def lower(scale):
        return float(np.min(span * scale - d))

    return lower


def sample(s, grid):
    a = axes(s)
    x, w = np.polynomial.legendre.leggauss(grid)
    if s.target in ("rod", "slab"):
        p = np.stack(np.meshgrid(x, x, x, indexing="ij"), axis=-1).reshape(-1, 3)
        wt = np.prod(np.meshgrid(w / 2, w / 2, w / 2, indexing="ij"), axis=0).ravel()
        diagnostic = np.tril(np.ones((4, 3)), k=-1)
    else:
        z, r, phi = [
            t.ravel()
            for t in np.meshgrid(
                x,
                np.sqrt((1 + x) / 2),
                (np.arange(2 * grid) + 0.5) * np.pi / grid,
                indexing="ij",
            )
        ]
        wt = np.prod(
            np.meshgrid(w / 2, w / 2, np.full(2 * grid, 1 / (2 * grid)), indexing="ij"),
            axis=0,
        ).ravel()
        if s.target != "cylinder":
            wt *= 1.5 * (1 - z * z)
            r *= np.sqrt(1 - z * z)
        p = np.column_stack([r * np.cos(phi), r * np.sin(phi), z])
        diagnostic = np.vstack([np.zeros(3), np.eye(3)])
    return np.vstack([p, diagnostic]) * a, np.r_[wt, np.zeros(4)]
