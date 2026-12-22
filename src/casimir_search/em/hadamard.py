"""Interior PEC Green traces for a fixed, positively weighted target.

All surface sensitivities use the normal pointing out of the vacuum.
One block solve per frequency supplies every sampled boundary point.
"""

from dataclasses import dataclass

import numpy as np

from casimir_search.quadrature import rule

from .radial import unit
from .runtime import CPU
from .sources import traces


@dataclass(frozen=True)
class Boundary:
    xyz: np.ndarray
    normal: np.ndarray
    area: np.ndarray

    def __post_init__(self):
        if (
            self.xyz.shape != (len(self.area), 3)
            or self.normal.shape != self.xyz.shape
            or self.area.ndim != 1
            or not np.all(self.area > 0)
        ):
            raise ValueError("Invalid surface rule")
        np.testing.assert_allclose(np.linalg.norm(self.normal, axis=1), 1, atol=1e-10)

    def tangents(self):
        n = self.normal
        a = unit(np.cross(n, np.eye(3)[np.argmin(abs(n), axis=1)]))
        return np.stack([a, np.cross(n, a)], axis=1)


@dataclass(frozen=True)
class Sources:
    boundary: Boundary
    external: np.ndarray

    def __post_init__(self):
        if self.external.shape != self.boundary.xyz.shape or np.any(
            ((self.external - self.boundary.xyz) * self.boundary.normal).sum(1) <= 0
        ):
            raise ValueError("Sources must lie beyond each tangent plane")


def _block(x, y, k, xp, *, curl=False, left=None, right=None):
    v = traces(x, y, k, xp, curl=curl)
    if left is not None:
        v = left[:, None] @ v
    if right is not None:
        v = v @ right.transpose(0, 2, 1)[None]
    return v.transpose(0, 2, 1, 3).reshape(len(x) * v.shape[2], -1)


def _coefficients(xp, k, s, t, z, p):
    m = _block(s, z, k, xp, curl=True, left=t, right=t)
    rhs = xp.stack([_block(s, p, k, xp, curl=c, left=t) for c in (False, True)], axis=1)
    return xp.linalg.solve(m, rhs.reshape(len(m), -1))


def _energy(xp, k, z, t, p, coef):
    result = []
    for j in range(2):
        a = _block(p, z, k, xp, curl=not j, right=t)
        # Second curl supplies a minus, canceled by the magnetic energy sign.
        c = coef.reshape(len(coef), 2, -1)[:, j]
        result.append((a * c.T).reshape(len(p), 3, -1).sum(axis=(1, 2)))
    return xp.stack(result)


def _density(xp, k, z, t, p, coef, x, n, tau, wt):
    # Rows are k q_n and the two tangential components of curl q.
    normal = n[:, None, :]
    rows = len(x)
    a = _block(x, z, k, xp, curl=True, left=normal, right=t)
    b = -_block(x, z, k, xp, left=tau, right=t)
    op = xp.concatenate([a, b])
    free = []
    for j in (False, True):
        v = _block(x, p, k, xp, curl=j, left=normal)
        u = _block(x, p, k, xp, curl=not j, left=tau)
        free.append(xp.concatenate([v, -u if j else u]))
    field = xp.stack(free, axis=1).reshape(3 * rows, -1) - op @ coef
    norms = (field * field).reshape(3 * rows, 2, len(p), 3).sum(3) @ wt
    return norms[:rows] + norms[rows:].reshape(rows, 2, 2).sum(1)


def solve(system, target, weights, evaluation, order, cutoff, runtime=CPU, batch=512):
    """Return signed E/B means, signed gradient columns and frequency contributions."""
    if (
        np.any(weights < 0)
        or not np.isclose(weights.sum(), 1)
        or target.shape != (len(weights), 3)
        or batch < 1
        or cutoff <= 0
    ):
        raise ValueError("Expected normalized positive cubature and a positive cutoff")
    xp = runtime.xp
    b = system.boundary
    s, t, z, p, wt, x, n, tau = map(
        xp.asarray,
        (
            b.xyz,
            b.tangents(),
            system.external,
            target,
            weights,
            evaluation.xyz,
            evaluation.normal,
            evaluation.tangents(),
        ),
    )
    grad = xp.zeros((len(x), 2))
    spec = []
    sign = xp.array([-1.0, 1.0])
    with runtime.errors():
        for k, w in zip(*rule(order, 0, cutoff), strict=True):
            c = _coefficients(xp, k, s, t, z, p)
            factor = w / (2 * np.pi)
            spec.append(factor * (_energy(xp, k, z, t, p, c) @ wt))
            for start in range(0, len(x), batch):
                sl = slice(start, start + batch)
                grad[sl] += (
                    factor
                    * sign
                    * _density(xp, k, z, t, p, c, x[sl], n[sl], tau[sl], wt)
                )
            del c
    grad, spec = map(runtime.host, (grad, xp.stack(spec)))
    if not np.all(np.isfinite(grad)) or not np.all(np.isfinite(spec)):
        raise ArithmeticError("Nonfinite Maxwell response")
    return spec.sum(0), grad, spec
