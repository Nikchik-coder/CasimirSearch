"""Finite PEC box reference from vacuum images, independent of surface currents."""

import numpy as np

from casimir_search.quadrature import rule

from .mesh import Surface


def box_surface(cells, lengths=(1.0, 1.0, 1.0)):
    """One closed, centered conductor with conforming grids on all six sides."""
    lengths = np.asarray(lengths, dtype=float)
    if (
        lengths.shape != (3,)
        or not np.isfinite(lengths).all()
        or lengths.min() <= 0
        or cells < 1
    ):
        raise ValueError("Invalid cavity dimensions")
    nodes = np.linspace(-0.5, 0.5, cells + 1)
    faces = []
    x, y = np.meshgrid(nodes, nodes, indexing="ij")
    for axis in range(3):
        for side in (-0.5, 0.5):
            p = (
                np.roll(np.stack([np.full_like(x, side), x, y], axis=-1), axis, axis=-1)
                * lengths
            )
            a, b, c, d = p[:-1, :-1], p[1:, :-1], p[1:, 1:], p[:-1, 1:]
            faces.append(np.stack([a, b, c, a, c, d], axis=2).reshape(-1, 3, 3))
    return Surface(np.concatenate(faces))


def image_density(probes, lengths=(1.0, 1.0, 1.0), *, order=48, terms=10):
    """Interior T00 for an axis-aligned box. Coordinates are relative to its center.

    Sum the even-reflection images of the free electric and magnetic
    equal-time covariances. Use the reciprocal lattice for small heat times.
    """
    sides = np.asarray(lengths, float)
    p = np.asarray(probes, float)
    if (
        sides.shape != (3,)
        or p.ndim != 2
        or p.shape[1] != 3
        or not np.isfinite(sides).all()
        or not np.isfinite(p).all()
        or (2 * abs(p) >= sides).any()
        or order < 1
        or terms < 1
    ):
        raise ValueError("Use finite interior probes and positive quadrature settings")
    scale = sides.min()
    d = sides / scale
    p = p / scale
    n = np.arange(-terms, terms + 1, dtype=float)[:, None]
    u, w = rule(order, 0.0, 1.0)
    total = np.zeros(len(p))
    for reciprocal in (True, False):
        for node, weight in zip(u, w):
            t = node**2 if reciprocal else node**-2
            jac = 2 * node**3 if reciprocal else 2 / node**5
            if reciprocal:
                exponent = (np.pi * n / (2 * d)) ** 2 / t
                a = np.sqrt(np.pi / t) / (2 * d) * np.exp(-exponent)
                direct = a.sum(0)
                longitudinal = (-2 * exponent * a).sum(0)
                reflected = (
                    a[:, None, :] * np.cos(np.pi * n[:, None, :] * (1 + 2 * p / d))
                ).sum(0)
            else:
                exponent = t * (2 * n * d) ** 2
                a = np.exp(-exponent)
                direct = a.sum(0)
                longitudinal = ((2 * exponent - 1) * a).sum(0)
                reflected = np.exp(-t * ((2 * n[:, None, :] + 1) * d + 2 * p) ** 2).sum(
                    0
                )
            # Drop the zero translation. For two reflections the unreflected
            # coordinate contributes (2*t*distance_i**2 - 1) to the heat sum.
            value = 1 - np.prod(direct)
            for i in range(3):
                value = (
                    value + longitudinal[i] * reflected[:, i - 1] * reflected[:, i - 2]
                )
            total += weight * jac * value
    return total / (np.pi**2 * scale**4)
