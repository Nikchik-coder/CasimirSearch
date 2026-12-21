"""Dense CPU reference model for static, disjoint perfect conductors."""

from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from casimir_search.quadrature import rule

from .basis import rwg
from .green import VacuumKernel, gradient, probe_fields
from .mesh import validate_scene
from .observables import stress_tensor


@dataclass(frozen=True)
class Solution:
    tensor: np.ndarray
    interaction_tensor: np.ndarray
    forces: np.ndarray
    interaction_energy: float
    edges: int


def _matrix(g, currents, k):
    def contract(a):
        return a.T @ (a.T @ g).T

    m = contract(currents.divergence)
    for j in currents.components:
        m += k**2 * contract(j)
    return (m + m.T) / 2


def _forces(currents, k, kernel, g, factor):
    # A rigid displacement affects only off-diagonal blocks. Contract the
    # derivative of G with the inverse projected onto quadrature points.
    force = np.zeros((len(currents.blocks), 3))
    if len(force) == 1:
        return force
    inv = cho_solve(factor, np.eye(len(factor[0])), check_finite=False)
    for a, b in combinations(range(len(force)), 2):
        p, i = currents.blocks[a]
        q, j = currents.blocks[b]

        def project(basis, p=p, q=q, i=i, j=j):
            return (basis[p, i] @ inv[i, j]) @ basis[q, j].T

        weight = project(currents.divergence)
        for component in currents.components:
            weight += k * k * project(component)
        dg = gradient(
            currents.points[p], currents.points[q], k, kernel.distance[p, q], g[p, q]
        )
        # Each pair contributes twice to Tr(M^-1 dM).
        f = -np.array([np.sum(weight * axis) for axis in dg])
        force[a] += f
        force[b] -= f
    return force


def _covariance(fields, factor):
    solved = cho_solve(
        factor, fields.reshape(-1, fields.shape[-1]).T, check_finite=False
    )
    response = solved.T.reshape(fields.shape)

    def contract(part):
        return np.einsum("pie,pje->pij", fields[:, part], response[:, part])

    c = contract(slice(3)) - contract(slice(3, 6))
    return (c + c.transpose(0, 2, 1)) / 2


def _logdet(factor):
    return 2 * np.log(np.diag(factor[0])).sum()


def solve(
    bodies, probes, *, order=20, cutoff=20.0, basis=rwg, kernel_factory=VacuumKernel
):
    """Integrate scattered fields in vacuum. All input lengths share one unit."""
    bodies = tuple(bodies)
    probes = np.asarray(probes, float)
    if order < 1 or cutoff <= 0 or not np.isfinite(cutoff):
        raise ValueError("Invalid frequency quadrature")
    validate_scene(bodies, probes)
    currents = basis(bodies)
    triangles = np.concatenate([b.triangles for b in bodies])
    kernel = kernel_factory(triangles, currents.points)
    total = np.zeros((len(probes), 3, 3))
    isolated = np.zeros_like(total)
    forces = np.zeros((len(bodies), 3))
    energy = 0.0
    frequencies, weights = rule(order, 0, cutoff)
    for k, w in zip(frequencies, weights / np.pi):
        g = kernel.evaluate(k)
        m = _matrix(g, currents, k)
        full = cho_factor(m)
        solo = []
        if len(bodies) > 1:
            solo = [(i, cho_factor(m[i, i])) for _, i in currents.blocks]
            energy += w * (_logdet(full) - sum(_logdet(f) for _, f in solo)) / 2
            forces += w * _forces(currents, k, kernel, g, full)
        for start in range(0, len(probes), 64):
            batch = slice(start, start + 64)
            fields = probe_fields(probes[batch], currents, k)
            total[batch] += w * _covariance(fields, full)
            for i, factor in solo:
                isolated[batch] += w * _covariance(fields[:, :, i], factor)
    if len(bodies) == 1:
        isolated = total
    return Solution(
        stress_tensor(total),
        stress_tensor(total - isolated),
        forces,
        float(energy),
        len(m),
    )
