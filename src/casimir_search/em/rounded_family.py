"""Geometry helpers for a sphere-to-cube family at fixed clearance.
Coordinates (...,3) and lengths in a single unit L. NumPy only.
The signed field is for a closed surface. Keep only the zero level.
For segmented surfaces clip the zero level by planes without capping the cuts.
This is geometry code only. It supplies no electromagnetic results.
"""

from math import pi, sqrt

import numpy as np


def radius(k, b=0.30, h=0.35):
    """Core half side k. The full body is [-k,k]^3 plus a ball of radius R."""
    t = b / 2
    if not (b > 0 and h > 0 and 0 <= k <= t + h):
        raise ValueError("Require b,h>0 and 0<=k<=b/2+h")
    return h + sqrt(3) * (t - k) if k <= t else max(0.0, t + h - k)


def area(k, b=0.30, h=0.35):
    """Exact area of the complete uncut boundary, counting the wall once."""
    r = radius(k, b, h)
    return 24 * k * k + 12 * pi * k * r + 4 * pi * r * r


def sdf(points, k, b=0.30, h=0.35):
    """Signed distance to the complete boundary. Negative in the interior."""
    v = np.abs(np.asarray(points, dtype=float)) - k
    return (
        np.linalg.norm(np.maximum(v, 0.0), axis=-1)
        + np.minimum(np.max(v, axis=-1), 0.0)
        - radius(k, b, h)
    )


def radial_points(directions, k, b=0.30, h=0.35):
    """Exact continuum surface points by bisection. Tessellation still has chord error."""
    u = np.array(directions, dtype=float, copy=True)
    if u.shape[-1] != 3 or not np.isfinite(u).all():
        raise ValueError("bad directions")
    lengths = np.linalg.norm(u, axis=-1, keepdims=True)
    if (lengths <= 0).any():
        raise ValueError("zero direction")
    u /= lengths
    left = np.zeros_like(lengths)
    right = np.full_like(left, sqrt(3) * k + radius(k, b, h) + h)
    for _ in range(54):
        mid = (left + right) * 0.5
        inside = (sdf(u * mid, k, b, h) < 0)[..., None]
        left = np.where(inside, mid, left)
        right = np.where(inside, right, mid)
    return u * ((left + right) * 0.5)


def patch_planes(axis, sign, g):
    """Keep x with A @ x >= d, using four half-spaces per signed face.
    For the +x face these inequalities are x>=abs(y)+g/sqrt(2),
    x>=abs(z)+g/sqrt(2). Adjacent signed faces are at least g apart.
    Use g>0 only. A welded reference requires a single joined mesh.
    """
    if g <= 0 or axis not in (0, 1, 2) or sign not in (-1, 1):
        raise ValueError("bad patch specification")
    e = np.eye(3)
    A = np.array(
        [sign * e[axis] + s * e[j] for j in range(3) if j != axis for s in (-1, 1)]
    )
    return A, np.full(4, g / sqrt(2))


def patch_possible(k, g, b=0.30, h=0.35):
    """Positive-area patches require an axial intercept above g/sqrt(2)."""
    return g > 0 and k + radius(k, b, h) > g / sqrt(2)


def axial_port_keep(points, diameter):
    """Keep wall points outside a z-axis cylinder for two opposite openings.
    Clip the surface against the cylinder with no caps. Do not mask vertices alone.
    """
    if diameter <= 0:
        raise ValueError("diameter must be positive")
    return np.linalg.norm(np.asarray(points)[..., :2], axis=-1) >= diameter / 2


def seed_k(b=0.30, h=0.35):
    t = b / 2
    return [
        0.0,
        t / 4,
        t / 2,
        3 * t / 4,
        t,
        t + h / 8,
        t + h / 4,
        t + h / 2,
        t + 3 * h / 4,
        t + 7 * h / 8,
        t + h,
    ]


if __name__ == "__main__":
    rng = np.random.default_rng(433)
    for b in [0.30, 0.45, 0.60, 0.90]:
        t = b / 2
        h = 0.35
        assert np.isclose(area(0.0, b, h), 4 * pi * (sqrt(3) * t + h) ** 2)
        assert np.isclose(area(t + h, b, h), 6 * (b + 2 * h) ** 2)
        dirs = np.vstack((np.eye(3), np.ones(3), rng.normal(size=(4096, 3))))
        for k in seed_k(b, h):
            points = radial_points(dirs, k, b, h)
            assert np.max(np.abs(sdf(points, k, b, h))) < 1.0e-12
            distance = np.linalg.norm(np.maximum(np.abs(points) - t, 0.0), axis=-1)
            assert abs(np.min(distance) - h) < 1.0e-12
            if k == t:
                assert np.max(np.abs(distance - h)) < 1.0e-12
            for g in [0.01, 0.10, 1.00]:
                if not patch_possible(k, g, b, h):
                    continue
                gap = g / sqrt(2)
                lo = gap
                hi = k + radius(k, b, h) + h
                for _ in range(55):
                    v = (lo + hi) / 2
                    if sdf([v, v - gap, 0], k, b, h) <= 0:
                        lo = v
                    else:
                        hi = v
                P = np.array([lo, lo - gap, 0])
                Q = P[[1, 0, 2]]
                for i, p in enumerate((P, Q)):
                    A, d = patch_planes(i, 1, g)
                    assert np.all(A @ p >= d - 1.0e-12)
                    assert abs(sdf(p, k, b, h)) < 1.0e-12
                assert abs(np.linalg.norm(P - Q) - g) < 1.0e-12
    print("Closed surfaces, area endpoints, clearance and seam witnesses passed.")
    for k in seed_k():
        print(f"k={k:.6f} R={radius(k):.6f} A={area(k):.8f}")
