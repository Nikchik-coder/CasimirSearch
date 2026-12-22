"""Galerkin pair integrals with singularity-removing changes of variables."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.sparse import csr_matrix, triu
from scipy.spatial import cKDTree

from casimir_search.quadrature import rule


def _cube(n, dim):
    x, w = rule(n, 0.0, 1.0)
    nodes = np.meshgrid(*([x] * dim), indexing="ij")
    weights = np.prod(np.meshgrid(*([w] * dim), indexing="ij"), axis=0)
    return tuple(v.ravel() for v in nodes) + (weights.ravel(),)


def _bary(x, y):
    return np.column_stack((1 - x - y, x, y))


def _self(n):
    # Split the difference hexagon by the single positive (or negative)
    # barycentric component. The overlap at fixed difference is a simplex
    # scaled by 1-r. Average the two linear shape functions over it exactly.
    r, t, w = _cube(n, 2)
    a = 1 - r
    cov = a[:, None, None] ** 2 * (3 * np.eye(3) - 1) / 9
    for i in range(3):
        x = np.roll(_bary(a / 3, a / 3), i, axis=1)
        y = np.roll(_bary(a / 3 + r * t, a / 3 + r * (1 - t)), i, axis=1)
        yield x, y, 2 * w * r * a**2, cov
        yield y, x, 2 * w * r * a**2, cov


def _edge(n):
    # For A=(1-s-u,s,u) and B=(1-t-v,t,v), first take s>=t.
    # Split according to which of a=s-t+u and v is larger, then reflect.
    r, q, b, w = _cube(n, 3)
    t = (1 - r) / 2
    direction = np.array([-1.0, 1.0, 0.0])
    cov = (1 - r[:, None, None]) ** 2 * np.outer(direction, direction) / 3
    for a, v in ((r, r * q), (r * q, r)):
        x = _bary(t + a * (1 - b), a * b)
        y = _bary(t, v)
        weight = 4 * w * r * a * (1 - r)
        yield x, y, weight, cov
        yield y, x, weight, cov


def _vertex(n):
    # The larger radius from the shared vertex is h. The Jacobian h^3 q
    # leaves a bounded integrand even for the static Coulomb kernel.
    h, q, s, t, w = _cube(n, 4)
    x = _bary(h * s, h * (1 - s))
    y = _bary(h * q * t, h * q * (1 - t))
    yield x, y, 4 * w * h**3 * q, 0.0
    yield y, x, 4 * w * h**3 * q, 0.0


def _separate(n):
    r, s, t, u, w = _cube(n, 4)
    yield _bary(r * s, r * (1 - s)), _bary(t * u, t * (1 - u)), 4 * w * r * t, 0.0


@lru_cache(maxsize=24)
def pair_rule(common, n):
    """Barycentric points and weights for the original three-node RWG blocks."""
    if common not in (0, 1, 2, 3) or not 3 <= n <= 14:
        raise ValueError("Invalid pair type or order")
    points = []
    weights = []
    for x, y, w, cov in (_separate, _vertex, _edge, _self)[common](n):
        # The inverse of the three-point barycentric matrix is 2 I - 11^T/3.
        # The RWG values already include A/3 on each side.
        product = (2 * x[:, :, None] - 1 / 3) * (2 * y[:, None, :] - 1 / 3) + cov
        weights.append((9 * w[:, None, None] * product).reshape(-1, 9))
        points.append(np.column_stack([np.ones(len(w)), x[:, 1:], y[:, 1:]]))
    return np.vstack(points).T.copy(), np.vstack(weights)


def _aligned(triangles, i, j):
    """Permute common vertices first and in the same order on both panels."""
    match = (triangles[i, :, None, :] == triangles[j, None, :, :]).all(-1)
    left = np.argsort(~match.any(axis=2), axis=1, kind="stable")
    aligned = np.take_along_axis(match, left[:, :, None], axis=1)
    rank = np.where(aligned, np.arange(3)[None, :, None], 3).min(axis=1)
    right = np.argsort(rank, axis=1, kind="stable")
    return 3 * i[:, None] + left, 3 * j[:, None] + right


def panel_pairs(triangles, minimum_common, near):
    """Return pairs of node triples, with a unique representative per pair."""
    count = len(triangles)
    diagonal = np.arange(3 * count).reshape(-1, 3)
    yield 3, diagonal, diagonal
    if minimum_common == 3:
        return
    _, indices = np.unique(triangles.reshape(-1, 3), axis=0, return_inverse=True)
    incidence = csr_matrix(
        (np.ones(indices.size), (np.arange(indices.size) // 3, indices.ravel()))
    )
    shared = triu(incidence @ incidence.T, k=1, format="coo")
    for common in range(2, minimum_common - 1, -1):
        chosen = shared.data == common
        if chosen.any():
            yield common, *_aligned(triangles, shared.row[chosen], shared.col[chosen])
    if near:
        center = triangles.mean(1)
        lengths = np.linalg.norm(triangles - np.roll(triangles, 1, axis=1), axis=2).max(
            1
        )
        i, j = (
            cKDTree(center).query_pairs(near * lengths.max(), output_type="ndarray").T
        )
        close = (
            np.linalg.norm(center[i] - center[j], axis=1)
            <= near * (lengths[i] + lengths[j]) / 2
        )
        i, j = i[close], j[close]
        adjacent = shared.row.astype(np.int64) * count + shared.col
        keep = ~np.isin(i * count + j, adjacent)
        if keep.any():
            yield 0, diagonal[i[keep]], diagonal[j[keep]]


def pair_distances(x, y, points, xp):
    """Separate the two panel origins to preserve translation invariance."""
    v = xp.stack(
        [
            x[:, 0] - y[:, 0],
            x[:, 1] - x[:, 0],
            x[:, 2] - x[:, 0],
            y[:, 0] - y[:, 1],
            y[:, 0] - y[:, 2],
        ],
        axis=-1,
    )
    delta = v.reshape(-1, 5) @ points
    return xp.sqrt((delta.reshape(len(x), 3, -1) ** 2).sum(axis=1))


@dataclass(frozen=True)
class PanelRule:
    """Replace self blocks, then optionally edges, vertices and disjoint neighbors."""

    order: int = 6
    minimum_common: int = 1
    near: float = 0.0

    def __post_init__(self):
        if (
            self.minimum_common not in (1, 2, 3)
            or not 3 <= self.order <= 12
            or not 0 <= self.near <= 3
        ):
            raise ValueError("Invalid panel settings")
        if self.near and self.minimum_common != 1:
            raise ValueError(
                "Correct all touching pairs before including nearby panels"
            )

    def prepare(self, triangles, xp):
        nodes = xp.asarray(triangles.reshape(-1, 3))
        blocks = []
        total = 0
        for common, left, right in panel_pairs(
            triangles, self.minimum_common, self.near
        ):
            points, weights = map(xp.asarray, pair_rule(common, self.order))
            total += len(left) * len(weights)
            if total > 300_000_000:
                raise ValueError(
                    "Panel distance cache exceeds 2.4 GB. Reduce order or face count."
                )
            size = max(1, 2_000_000 // len(weights))
            for start in range(0, len(left), size):
                i, j = (
                    xp.asarray(left[start : start + size]),
                    xp.asarray(right[start : start + size]),
                )
                distance = pair_distances(nodes[i], nodes[j], points, xp)
                blocks.append((i, j, distance, weights, common == 3))

        def correct(g, k):
            for i, j, r, w, self_pair in blocks:
                value = ((xp.exp(-k * r) / r) @ w).reshape(-1, 3, 3) / (4 * np.pi)
                if self_pair:
                    value = (value + value.transpose(0, 2, 1)) / 2
                g[i[:, :, None], j[:, None, :]] = value
                if not self_pair:
                    g[j[:, :, None], i[:, None, :]] = value.transpose(0, 2, 1)

        return correct

    def cross(self, left, right, xp):
        """Disjoint near pairs in a rectangular block, using the same product rule."""
        if not self.near:
            return None

        def geometry(triangles):
            diam = np.linalg.norm(triangles - np.roll(triangles, 1, axis=1), axis=2)
            return cKDTree(triangles.mean(1)), diam.max(1)

        a, d = geometry(left)
        b, e = geometry(right)
        pairs = a.sparse_distance_matrix(
            b, self.near * (d.max() + e.max()) / 2, output_type="coo_matrix"
        )
        keep = pairs.data <= self.near * (d[pairs.row] + e[pairs.col]) / 2
        if not keep.any():
            return None
        points, weights = map(xp.asarray, pair_rule(0, self.order))
        if keep.sum() * len(weights) > 300_000_000:
            raise ValueError("Cross-panel distance cache exceeds 2.4 GB")
        blocks = []
        size = max(1, 2_000_000 // len(weights))
        rows, cols = pairs.row[keep], pairs.col[keep]
        for start in range(0, len(rows), size):
            i, j = rows[start : start + size], cols[start : start + size]
            r = pair_distances(xp.asarray(left[i]), xp.asarray(right[j]), points, xp)
            blocks.append(
                (
                    3 * xp.asarray(i)[:, None] + xp.arange(3),
                    3 * xp.asarray(j)[:, None] + xp.arange(3),
                    r,
                )
            )

        def correct(g, k):
            for i, j, r in blocks:
                value = ((xp.exp(-k * r) / r) @ weights).reshape(-1, 3, 3)
                g[i[:, :, None], j[:, None, :]] = value / (4 * np.pi)

        return correct
