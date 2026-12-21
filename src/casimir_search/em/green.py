"""Vacuum Green function and panel quadrature at imaginary wavenumber k."""

import numpy as np
from scipy.spatial.distance import cdist

from casimir_search.quadrature import rule


def _self_panels(triangles, points):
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

    def panel_values(k):
        x = k * length
        # Radial moments of 1 and u. Use series for the small first moment numerator.
        zero = -np.expm1(-x) / x
        first = np.where(x < 1e-4, 0.5 - x / 3 + x * x / 8, (zero - np.exp(-x)) / x)
        block = np.einsum("pqet,etj->pqj", weights * first, edge)
        block += np.eye(3) * np.sum(weights * (zero - first), axis=(2, 3))[:, :, None]
        return (block + block.transpose(0, 2, 1)) / 2

    return panel_values


class VacuumKernel:
    def __init__(self, triangles, points):
        self.distance = cdist(points, points)
        np.fill_diagonal(self.distance, np.inf)
        if self.distance.min() == 0:
            raise ValueError("Coincident quadrature points")
        self.panels = _self_panels(triangles, points)
        self.indices = np.arange(len(points)).reshape(-1, 3)

    def evaluate(self, k):
        g = np.exp(-k * self.distance) / (4 * np.pi * self.distance)
        i = self.indices
        g[i[:, :, None], i[:, None, :]] = self.panels(k)
        return g


def gradient(x, y, k, distance, g):
    """Gradient at x of the kernel between two disjoint point sets."""
    scale = -(k + 1 / distance) * g / distance
    for a, b in zip(x.T, y.T):
        yield (a[:, None] - b) * scale


def probe_fields(probes, currents, k):
    """Electric and magnetic source couplings shaped (probe, Cartesian axis, edge)."""
    r = cdist(probes, currents.points)
    g = np.exp(-k * r) / (4 * np.pi * r)
    grad = tuple(gradient(probes, currents.points, k, r, g))
    j = currents.components
    electric = [k * k * (g @ j[i]) - grad[i] @ currents.divergence for i in range(3)]
    magnetic = [k * (grad[i - 2] @ j[i - 1] - grad[i - 1] @ j[i - 2]) for i in range(3)]
    return np.stack(electric + magnetic, axis=1)
