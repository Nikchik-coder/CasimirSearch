"""Public interface to the pilot's geometry, quadrature and scalar solver."""

import numpy as np

from .backends import CPU, cuda_backend
from .ellipsoids import ALT, HIGH, LOW, ORDER, PI, R0, aligned, geometry, regular
from .quadrature import axis, cylinder, rule, whole_ray
from .reference import sphere_exact
from .scalar import solve_stress

__all__ = [
    "ALT",
    "HIGH",
    "LOW",
    "ORDER",
    "PI",
    "R0",
    "aligned",
    "axis",
    "cylinder",
    "geometry",
    "objective",
    "regular",
    "rule",
    "sphere_exact",
    "sphere_test",
    "stress",
    "whole_ray",
]


def stress(
    bodies, points, n=32, nf=18, limit=16.0, eta=0.60, rot=0, gpu=False, improved=False
):
    """Return minimal stress or columns (minimal, conformal) at exterior probes."""
    return solve_stress(
        bodies,
        points,
        n,
        nf,
        limit,
        eta,
        rot,
        backend=cuda_backend() if gpu else CPU,
        improved=improved,
    )


def objective(design, quad=None, **params):
    p, w = cylinder() if quad is None else quad
    return w @ stress(geometry(design), p, **params)


def sphere_test(n, **params):
    ball = (np.array([[0.0, 0.0, 1.34]]), np.eye(3)[None, :, :] * 0.34)
    return stress(ball, axis([0.0]), n=n, **params)[0]
