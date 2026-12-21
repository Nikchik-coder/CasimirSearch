"""Vacuum Green function and panel quadrature at imaginary wavenumber k."""

import numpy as np
from scipy.spatial.distance import cdist

from casimir_search.quadrature import rule


def _self_panels(triangles, points, xp=np):
    # Split each triangle at each target. Map a unit square to each subtriangle
    # by r = target + u * ((1-t)*a + t*b). The Jacobian u cancels the 1/r pole.
    targets = points.reshape(-1, 3, 3)
    a = triangles[:, None, :, :] - targets[:, :, None, :]
    b = np.roll(a, -1, axis=2)
    jacobian = np.linalg.norm(np.cross(a, b), axis=-1)
    t, w = rule(14, 0, 1)
    rays = a[..., None, :] * (1 - t[:, None]) + b[..., None, :] * t[:, None]
    length = np.linalg.norm(rays, axis=-1)
    # Convert the integrated source to the same units as a quadrature sample.
    area = jacobian.sum(axis=2) / 2
    weights = 3 * jacobian[..., None] * w / (4 * np.pi * length * area[..., None, None])
    # Linear basis through the three quadrature points, evaluated on each edge.
    at_vertex = 2 * np.eye(3) - 1 / 3
    edge = (1 - t[:, None]) * at_vertex[:, None, :] + t[:, None] * np.roll(
        at_vertex, -1, axis=0
    )[:, None, :]

    length, weights, edge = map(xp.asarray, (length, weights, edge))

    def panel_values(k):
        x = k * length
        # Radial moments of 1 and u. Use series for the small first moment numerator.
        zero = -xp.expm1(-x) / x
        first = xp.where(x < 1e-4, 0.5 - x / 3 + x * x / 8, (zero - xp.exp(-x)) / x)
        block = xp.einsum("pqet,etj->pqj", weights * first, edge)
        block += xp.eye(3) * xp.sum(weights * (zero - first), axis=(2, 3))[:, :, None]
        return (block + block.transpose(0, 2, 1)) / 2

    return panel_values


class VacuumKernel:
    def __init__(self, triangles, points, *, xp=np, distance=cdist, panels=None):
        self.xp = xp
        nodes = xp.asarray(points)
        self.distance = distance(nodes, nodes)
        xp.fill_diagonal(self.distance, xp.inf)
        if self.distance.min() == 0:
            raise ValueError("Coincident quadrature points")
        if panels is None:
            self_values = _self_panels(triangles, points, xp)
            i = xp.arange(len(points)).reshape(-1, 3)

            def correct(g, k):
                g[i[:, :, None], i[:, None, :]] = self_values(k)

            self.correct = correct
        else:
            self.correct = panels.prepare(triangles, xp)

    def evaluate(self, k):
        g = yukawa(self.distance, k, self.xp)
        self.correct(g, k)
        return g


def yukawa(r, k, xp):
    """Keep only one dense work array in addition to the distances."""
    g = -k * r
    xp.exp(g, out=g)
    g /= r
    g /= 4 * np.pi
    return g


def gradient(x, y, k, distance, g):
    """Gradient at x of the kernel between two disjoint point sets."""
    scale = -(k + 1 / distance) * g / distance
    for a, b in zip(x.T, y.T):
        yield (a[:, None] - b) * scale


def probe_fields(probes, currents, k, *, xp=np, distance=cdist):
    """Electric and magnetic source couplings shaped (probe, Cartesian axis, edge)."""
    r = distance(probes, currents.points)
    g = xp.exp(-k * r) / (4 * np.pi * r)
    grad = tuple(gradient(probes, currents.points, k, r, g))
    j = currents.components

    def apply(values, basis):
        return (basis.T @ values.T).T

    electric = [
        k * k * apply(g, j[i]) - apply(grad[i], currents.divergence) for i in range(3)
    ]
    magnetic = [
        k * (apply(grad[i - 2], j[i - 1]) - apply(grad[i - 1], j[i - 2]))
        for i in range(3)
    ]
    return xp.stack(electric + magnetic, axis=1)
