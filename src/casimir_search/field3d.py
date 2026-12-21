"""3-D scalar Dirichlet vacuum stress. Distances in a, hbar=c=1, float64."""

from functools import lru_cache

import numpy as np
from scipy.linalg import solve
from scipy.spatial.distance import cdist
from scipy.special import spherical_in, spherical_kn

PI = np.pi
R0 = 0.34
ORDER = ("z", "angle_offset", "radial_log", "aspect_log", "tilt")
LOW = np.array([-2.2, -0.06, -0.25, 0.0, -PI / 2])
HIGH = np.array([2.2, 0.06, 0.25, 0.18, PI / 2])
ALT = (-1.0) ** np.arange(6)


def regular(h=1.0, u=0.0, v=0.0, tilt=0.0, signs=ALT):
    return np.column_stack(
        [
            h * np.asarray(signs),
            np.zeros(6),
            np.full(6, u),
            np.full(6, v),
            np.full(6, tilt),
        ]
    )


def aligned(h=1.0, u=0.0, v=0.0, tilt=0.0):
    d = regular(h, u, v, tilt)
    d[::2, 1] = PI / 3
    return d


def geometry(design):
    d = np.asarray(design, float)
    # Accept both the initial angular windows and an extended paired family.
    bound = HIGH.copy()
    bound[1] += PI / 3
    if (
        d.shape != (6, 5)
        or not np.isfinite(d).all()
        or np.any(d < LOW - 1e-10)
        or np.any(d > bound + 1e-10)
    ):
        raise ValueError("Design must have six rows within bounds")
    z, offset, u, v, tilt = d.T
    phi = np.arange(6) * PI / 3 + offset
    er = np.column_stack([np.cos(phi), np.sin(phi), np.zeros(6)])
    et = np.column_stack([-np.sin(phi), np.cos(phi), np.zeros(6)])
    ez = np.array([0.0, 0.0, 1.0])
    c, s = np.cos(tilt)[:, None], np.sin(tilt)[:, None]
    basis = np.stack([er, c * et + s * ez, -s * et + c * ez], axis=1)
    semi = R0 * np.exp(np.stack([u, -u / 2 + v, -u / 2 - v], axis=1))
    centers = (1 + semi[:, 0, None]) * er + z[:, None] * ez
    r = semi.max(axis=1)
    if np.any((cdist(centers, centers) + 10 * np.eye(6)) <= r[:, None] + r[None, :]):
        raise ValueError("Bounding balls intersect")
    return centers, semi[:, :, None] * basis


@lru_cache(None)
def rule(n, lo, hi):
    x, w = np.polynomial.legendre.leggauss(n)
    return (hi + lo) / 2 + (hi - lo) * x / 2, (hi - lo) * w / 2


def cylinder(nr=1, na=6, nz=3, radius=0.35, half=0.4):
    # Uniform measure in squared radius and z.
    r, wr = rule(nr, 0.0, 1.0)
    z, wz = rule(nz, -1.0, 1.0)
    phi = 2 * PI * np.arange(na) / na
    p = np.array(
        [
            (radius * np.sqrt(t) * np.cos(a), radius * np.sqrt(t) * np.sin(a), half * b)
            for t in r
            for a in phi
            for b in z
        ]
    )
    weights = (
        wr[:, None, None] * np.ones((1, na, 1)) * wz[None, None, :] / (2 * na)
    ).ravel()
    return p, weights


def axis(z):
    return np.column_stack([np.zeros((len(z), 2)), z])


def whole_ray(n=32):
    # finite core plus two semi-infinite tails, z=+/-4/t
    z, w = rule(n, -4.0, 4.0)
    t, v = rule(max(10, n // 2), 0.0, 1.0)
    return axis(np.r_[z, 4 / t, -4 / t]), np.r_[w, 4 * v / t**2, 4 * v / t**2]


@lru_cache(None)
def directions(n, rot):
    j = np.arange(n) + 0.5
    h = 1 - 2 * j / n
    a = j * PI * (3 - np.sqrt(5.0))
    r = np.sqrt(1 - h * h)
    unit = np.column_stack([r * np.cos(a), r * np.sin(a), h])
    if rot:
        from scipy.spatial.transform import Rotation

        unit = (
            unit
            @ Rotation.from_rotvec([0.49 * rot, 0.73 * rot, 0.38 * rot]).as_matrix()
        )
    return unit


def nodes(bodies, n, eta=0.60, rot=0):
    if not 0 < eta < 1:
        raise ValueError("Interior source fraction must be in (0,1)")
    centers, axes = bodies
    dr = directions(n, rot) @ axes
    return tuple((centers[:, None] + scale * dr).reshape(-1, 3) for scale in (1.0, eta))


def backend(gpu):
    if gpu:
        import cupy

        return cupy
    return np


def stress(
    bodies, points, n=32, nf=18, limit=16.0, eta=0.60, rot=0, gpu=False, improved=False
):
    """Minimal Tkk or columns (minimal, conformal). Outside the solid bodies only."""
    from contextlib import nullcontext

    xp = backend(gpu)
    if gpu:
        import cupyx
    X, Y = nodes(bodies, n, eta, rot)
    P = np.asarray(points, dtype=np.float64)
    centers, axes = bodies
    for c, A in zip(centers, axes):
        if (np.linalg.norm((P - c) @ np.linalg.inv(A), axis=1) <= 1.0).any():
            raise ValueError("A probe touches a body")
    # d and dz/r at probes. Each source and each collocation site participates.
    if gpu:
        X, Y, P = map(xp.asarray, (X, Y, P))

    def dist(A, B):
        if gpu:
            return xp.sqrt(
                xp.maximum(
                    0, (A * A).sum(1)[:, None] + (B * B).sum(1)[None, :] - 2 * A @ B.T
                )
            )
        return cdist(A, B)

    D = dist(X, Y)
    r = dist(xp.concatenate([Y, X]), P)
    cos = (xp.concatenate([Y[:, 2], X[:, 2]])[:, None] - P[:, 2]) / r
    L = len(X)
    k = len(P)
    res = xp.zeros(k, dtype=xp.float64)
    change = xp.zeros_like(res)
    with cupyx.errstate(linalg="raise") if gpu else nullcontext():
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
            ans = (
                xp.linalg.solve(M, rhs)
                if gpu
                else solve(M, rhs, check_finite=False, assume_a="gen")
            )

            def bil(i, j, components=components, ans=ans):
                return xp.sum(components[i][:L] * ans[:, j * k : (j + 1) * k], axis=0)

            grad = bil(1, 1)
            res += w * (f * f * bil(0, 0) - grad)
            if improved:
                change += w * (bil(2, 0) + bil(0, 2) + 2 * grad) / 6
    out = (xp.stack([res, res + change], axis=1) if improved else res) / (4 * PI**2)
    if gpu:
        out = xp.asnumpy(out)
    if not np.all(np.isfinite(out)):
        raise FloatingPointError("Non-finite stress")
    return out


def objective(design, quad=None, **params):
    p, w = cylinder() if quad is None else quad
    return w @ stress(geometry(design), p, **params)


def sphere_exact(b=0.34, d=1.34, lmax=16):
    """Independent exterior spherical partial waves, probe on the polar axis."""
    f, w = rule(80, 0.0, 25.0)
    l = np.arange(lmax + 1)[:, None]

    def K(t, der=False):
        return 2 / PI * spherical_kn(l, t, derivative=der)

    ratio = spherical_in(l, b * f) / K(b * f)
    modes = (2 * l + 1) * f**3 * ratio * (K(d * f) ** 2 - K(d * f, True) ** 2)
    return modes.sum(axis=0) @ w / (4 * PI**2)


def sphere_test(n, **params):
    ball = (np.array([[0.0, 0.0, 1.34]]), np.eye(3)[None, :, :] * 0.34)
    return stress(ball, axis([0.0]), n=n, **params)[0]
