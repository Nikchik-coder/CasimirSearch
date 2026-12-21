"""Interior-edge Rao-Wilton-Glisson functions on triangular conductor surfaces."""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix


@dataclass(frozen=True)
class Currents:
    points: np.ndarray
    components: tuple[csr_matrix, ...]
    divergence: csr_matrix
    # Slices of quadrature rows and basis columns for each rigid body.
    blocks: tuple[tuple[slice, slice], ...]


def _edge_pairs(triangles):
    _, index = np.unique(triangles.reshape(-1, 3), axis=0, return_inverse=True)
    faces = index.reshape(-1, 3)
    if len(np.unique(np.sort(faces, axis=1), axis=0)) != len(faces):
        raise ValueError("Duplicate triangle")
    edges = defaultdict(list)
    for t, face in enumerate(faces):
        for i in range(3):
            edges[tuple(sorted((face[i - 1], face[i - 2])))].append((t, i))
    if any(len(side) > 2 for side in edges.values()):
        raise ValueError("Non-manifold edge")
    # Open rims carry zero outward current. Isolated faces cannot be represented.
    pairs = [sides for sides in edges.values() if len(sides) == 2]
    if len({t for pair in pairs for t, _ in pair}) != len(faces):
        raise ValueError("Each triangle must share an edge with another triangle")
    return pairs


def rwg(bodies):
    """Three-point quadrature. Absorb weights into the basis and its divergence."""
    barycentric = np.eye(3) / 2 + 1 / 6
    xyz = np.concatenate([b.triangles for b in bodies])
    points = barycentric @ xyz
    rows, cols, current, div, blocks = [], [], [], [], []
    face = edge = 0
    for body in bodies:
        first = edge
        for pair in _edge_pairs(body.triangles):
            for (t, i), sign in zip(pair, (1, -1)):
                f = face + t
                rows.extend(range(3 * f, 3 * f + 3))
                cols.extend([edge] * 3)
                # ±(r-v)/(2A) and ±1/A, times A/3. Edge length cancels.
                current.extend(sign * (points[f] - xyz[f, i]) / 6)
                div.extend([sign / 3] * 3)
            edge += 1
        end = face + len(body.triangles)
        blocks.append((slice(face * 3, end * 3), slice(first, edge)))
        face = end

    def sparse(values):
        return csr_matrix((values, (rows, cols)), shape=(face * 3, edge))

    return Currents(
        points.reshape(-1, 3),
        tuple(sparse(v) for v in np.asarray(current).T),
        sparse(div),
        tuple(blocks),
    )


def assemble(g, currents, k, *, signs=(1, 1, 1)):
    """Contract current and divergence quadrature weights with the scalar kernel."""

    def contract(a):
        return a.T @ (a.T @ g).T

    m = contract(currents.divergence)
    for sign, j in zip(signs, currents.components, strict=True):
        m += (sign * k**2) * contract(j)
    return (m + m.T) / 2
