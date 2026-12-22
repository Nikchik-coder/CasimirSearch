"""Surface quadrature for offset shapes and independent continuation grids."""

import numpy as np

from .hadamard import Boundary, Sources
from .radial import unit
from .rounded_family import radial_points
from .targets import offset


def rays(n):
    u = np.tan(np.pi / 4 * ((np.arange(n) + 0.5) * 2 / n - 1))
    v, w = np.meshgrid(u, u)
    a = np.column_stack([np.ones(n * n), v.ravel(), w.ravel()])
    d = np.concatenate(
        [np.roll(a * [sign, 1, 1], i, axis=1) for i in range(3) for sign in (-1, 1)]
    )
    wt = np.tile(
        (1 + a[:, 1] ** 2)
        * (1 + a[:, 2] ** 2)
        * (np.pi / (2 * n)) ** 2
        / np.linalg.norm(a, axis=1) ** 3,
        6,
    )
    return unit(d), wt


def chart(s, n):
    d, w = rays(n)
    if s.target == "cube":
        p = radial_points(d, s.side / 2, s.side)
        normal = unit(p - np.clip(p, -s.side / 2, s.side / 2))
    else:
        p, normal = offset(d, s)
    area = w * (p * p).sum(1) / (normal * d).sum(1)
    return Boundary(p, normal, area)


def nested(a, R, n, depth):
    d, w = rays(n)
    if not 0 <= a < R or not 0 < depth < 1:
        raise ValueError("Invalid radii or source offset")
    if a == 0:
        return Sources(Boundary(d * R, d, w * R**2), d * R * (1 + depth))
    e, v = rays(max(4, n // 2))
    b = Boundary(
        np.vstack([d * R, e * a]), np.vstack([d, -e]), np.r_[w * R**2, v * a**2]
    )
    return Sources(b, np.vstack([d * R * (1 + depth), e * a * (1 - depth)]))


def ring(n, major, minor, depth):
    """Torus of revolution. Minor radius is offset tube radius."""
    if major <= (1 + depth) * minor:
        raise ValueError("Hidden focal surface")
    phi, theta = np.meshgrid(
        (np.arange(4 * n) + 0.5) * np.pi / (2 * n), (np.arange(2 * n) + 0.5) * np.pi / n
    )
    phi, theta = phi.ravel(), theta.ravel()
    radial = np.column_stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)])
    normal = radial * np.cos(theta[:, None])
    normal[:, 2] = np.sin(theta)
    p = major * radial + minor * normal
    w = 4 * np.pi**2 * minor * (major + minor * np.cos(theta)) / len(theta)
    return Sources(Boundary(p, normal, w), p + depth * minor * normal)


def ring_target(n, major, minor):
    x, w = np.polynomial.legendre.leggauss(n)
    phi, theta, r = np.meshgrid(
        np.pi * np.arange(4 * n) / (2 * n),
        np.pi * np.arange(2 * n) / n,
        minor * np.sqrt(0.5 + 0.5 * x),
    )
    R = major + r * np.cos(theta)
    p = np.stack([R * np.cos(phi), R * np.sin(phi), r * np.sin(theta)], axis=-1)
    return p.reshape(-1, 3), (R * w / (major * 16 * n * n)).ravel()
