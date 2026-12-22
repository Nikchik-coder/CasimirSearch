"""Periodic volume Maxwell resolvent on a nonuniform staggered Yee grid.

The PEC solve eliminates tangential electric edges. Diagonalizing the
one-dimensional difference operators avoids storing a dense volume inverse.
This implementation uses neither a free-space surface kernel nor panel rules.
"""

from dataclasses import dataclass
from itertools import pairwise

import numpy as np
from scipy.interpolate import CubicSpline

from .observables import stress_tensor
from .runtime import CPU


@dataclass(frozen=True)
class Rectangle:
    lo: tuple
    hi: tuple

    def __post_init__(self):
        d = np.asarray(self.hi) - self.lo
        if (
            d.shape != (3,)
            or not np.isfinite(d).all()
            or np.sum(d == 0) != 1
            or d.min() < 0
        ):
            raise ValueError("Expected a finite nonempty coordinate rectangle")


def _focused(stops, density, edge):
    # Nonuniform spacing near the seam. Preserve a regular target core.
    # Do not let the exterior cell count dominate the surface solve.
    nodes = []
    for a, b in pairwise(stops):
        u = np.linspace(a, b, 4097)
        near = np.minimum(u - a, b - u)
        width = np.minimum(
            1 / density + 0.45 * np.maximum(0, abs(u) - 0.5),
            edge + 0.5 * near + 0.16 * np.maximum(abs(u) - 0.5, 0),
        )
        mass = np.r_[
            0,
            np.cumsum((1 / width[:-1] + 1 / width[1:]) * 0.5 * (b - a) / (len(u) - 1)),
        ]
        n = max(1, round(mass[-1]))
        nodes.extend(np.interp(np.arange(n) * mass[-1] / n, mass, u))
    return np.array(nodes)


def grid(rectangles, density, period, grading=0.0, edge=0.0):
    """Include every PEC endpoint, coarsen only outside the conducting region."""
    if not rectangles or not 2 <= density <= 24 or not 4 <= period <= 14:
        raise ValueError("Invalid Yee mesh")
    if not 0 <= grading <= 0.85:
        raise ValueError("Invalid edge grading")
    for i in range(3):
        stops = np.unique([x[i] for r in rectangles for x in (r.lo, r.hi)])
        if abs(stops).max() >= period / 2 - 0.2:
            raise ValueError("Increase period")
        # Collapsing close but distinct edges would change the topology.
        if np.min(np.diff(stops), initial=1.0) < 1e-5:
            raise ValueError("Ill-conditioned grid")
        stops = np.r_[-period / 2, stops, period / 2]
        if edge:
            if not 0.001 <= edge <= 0.1 or grading:
                raise ValueError("Expected one type of grading")
            yield _focused(stops, density, edge)
            continue
        nodes = []
        for j, (a, b) in enumerate(pairwise(stops)):
            rate = density if j not in (0, len(stops) - 2) else max(4, density / 2)
            steps = max(1, round((b - a) * rate))
            u = np.arange(steps) / steps
            nodes.extend(
                a + (b - a) * (u - grading * np.sin(2 * np.pi * u) / (2 * np.pi))
            )
        yield np.array(nodes)


def difference(x, period):
    h = np.diff(np.r_[x, x[0] + period])
    dual = 0.5 * (h + np.roll(h, 1))
    eye = np.eye(len(x))
    return (np.roll(eye, -1, axis=0) - eye) / np.sqrt(h[:, None] * dual), h, dual


def heat_nodes(kmin, spacing=0.32):
    # 1/s = integral exp(u - s exp(u)) du. Resolve both the grid-scale
    # eigenvalues and the constant mode at the lowest positive frequency.
    if not 0 < spacing <= 0.4 or kmin <= 0:
        raise ValueError("Invalid heat transformation")
    t = np.exp(np.arange(-50.0, np.log(45 / kmin**2) + spacing, spacing))
    return t, spacing * t


class Heat:
    """1D heat matrices in the orthonormal node, edge and differentiated-node bases."""

    def __init__(self, x, period, t, probes, xp):
        d, h, dual = difference(x, period)
        u, s, vt = np.linalg.svd(d)
        s[-1] = 0.0
        modes = (vt.T, u, u * s)
        self.xp = xp
        self.t = xp.asarray(np.exp(-t[:, None] * s**2))
        self.base = list(map(xp.asarray, modes))
        self.left = []
        for i, b in enumerate(modes):
            location = x + 0.5 * h if i else x
            w = h if i else dual
            self.left.append(
                xp.asarray(
                    CubicSpline(
                        location, b / np.sqrt(w[:, None]), axis=0, extrapolate=False
                    )(probes)
                )
            )
        self.saved = {}

    def matrix(self, i, j, probe):
        key = (i, j, probe)
        if key not in self.saved:
            a = (self.left if probe else self.base)[i]
            self.saved[key] = (a * self.t[:, None, :]) @ self.base[j].T
        return self.saved[key]


@dataclass(frozen=True)
class Block:
    component: int
    indices: tuple
    probe: bool = False

    @property
    def size(self):
        return int(np.prod([s.stop - s.start for s in self.indices]))


def wall_blocks(rectangles, axes):
    for rect in rectangles:
        lo = [int(np.argmin(abs(x - a))) for x, a in zip(axes, rect.lo, strict=True)]
        hi = [int(np.argmin(abs(x - b))) for x, b in zip(axes, rect.hi, strict=True)]
        for i in range(3):
            if hi[i] > lo[i]:
                yield Block(
                    i,
                    tuple(
                        slice(a, b + int(i != j))
                        for j, (a, b) in enumerate(zip(lo, hi, strict=True))
                    ),
                )


def product(matrices, w):
    """Sum a weighted Kronecker product over heat times using one matrix multiply."""
    axes = sorted(range(3), key=lambda j: matrices[j].size)
    a, b, c = [matrices[i].reshape(len(w), -1) for i in axes]
    ab = (a[:, :, None] * b[:, None, :]).reshape(len(w), -1)
    result = ab.T @ (w[:, None] * c)
    shape = [n for i in axes for n in matrices[i].shape[1:]]
    perm = tuple(2 * axes.index(j) + d for d in (0, 1) for j in range(3))
    return (
        result.reshape(shape)
        .transpose(perm)
        .reshape(int(np.prod([m.shape[1] for m in matrices])), -1)
    )


def _mode(i, kind):
    return [kind if i == j else 0 for j in range(3)]


def coupling(heat, left, right, k, w, magnetic=False):
    """K=k²(curl* curl+k²)^−1 or curl K/k sampled at the detector."""
    i, j = left.component, right.component

    def term(a, b):
        values = [
            h.matrix(m, n, left.probe)[:, r, s]
            for h, m, n, r, s in zip(
                heat, a, b, left.indices, right.indices, strict=True
            )
        ]
        return product(values, w)

    if magnetic:
        if i == j:
            return 0.0
        m = _mode(j, 1)
        m[3 - i - j] = 2
        sign = 1 if (j - i) % 3 == 2 else -1
        return sign * k * term(m, _mode(j, 1))
    value = term(_mode(i, 2), _mode(j, 2))
    if i == j:
        value += k * k * term(_mode(i, 1), _mode(j, 1))
    return value


def spans(blocks):
    start = 0
    for b in blocks:
        yield b, slice(start, start + b.size)
        start += b.size


def independent_edges(blocks):
    """Eliminate duplicate tangential constraints along welded edges."""
    first = {}
    for b, r in spans(blocks):
        shape = tuple(i.stop - i.start for i in b.indices)
        for j, index in enumerate(np.ndindex(shape)):
            key = (
                b.component,
                *(i.start + n for i, n in zip(b.indices, index, strict=True)),
            )
            first.setdefault(key, r.start + j)
    return np.array(list(first.values()))


def volume(
    rectangles,
    side,
    count,
    density,
    period,
    order,
    cutoff,
    *,
    spacing=0.32,
    grading=0.0,
    mask=None,
    edge=0.0,
    tilt=0,
    runtime=CPU,
):
    """Scattered stress at cubic midpoints. Vacuum is the same empty periodic cell."""
    if (
        not 1 <= count <= 10
        or not 0 < side <= 1
        or not 1 <= order <= 80
        or not 0 < cutoff <= 80
    ):
        raise ValueError("Invalid volume quadrature")
    axes = list(grid(rectangles, density, period, grading, edge))
    if mask is not None:
        if not 0 < mask < 1 << len(rectangles):
            raise ValueError("Invalid subset")
        rectangles = [r for i, r in enumerate(rectangles) if mask & (1 << i)]
    if tilt:
        from .tangent import tilt_operator

        a, b = rectangles[-2:]
        if (
            tilt not in (-1, 1)
            or a.lo[0] >= b.lo[0]
            or a.lo[1:] != b.lo[1:]
            or a.hi[1:] != b.hi[1:]
            or any(
                a.lo[0] < p[0] < b.lo[0]
                for rect in rectangles
                for p in (rect.lo, rect.hi)
            )
        ):
            raise ValueError("Invalid tilt supports")
        axes[0] = axes[0][(axes[0] <= a.lo[0]) | (axes[0] >= b.lo[0])]
    blocks = list(wall_blocks(rectangles, axes))
    if tilt:
        blocks, projection = tilt_operator(axes, period, blocks, tilt < 0)
    dim = sum(b.size for b in blocks)
    if dim > 18500 or max(map(len, axes)) > 220:
        raise ValueError(f"Oversized volume system {dim}")
    xs = side * ((np.arange(count) + 0.5) / count - 0.5)
    freq, weights = np.polynomial.legendre.leggauss(order)
    freq = (freq + 1) * cutoff / 2
    xp = runtime.xp
    keep = independent_edges(blocks)
    active = len(keep)
    idx = xp.asarray(keep) if active != dim else None
    if tilt:
        if idx is not None or projection.shape[1] != dim:
            raise ValueError("Overlapping supports in tilted solve")
        active = projection.shape[0]
        restrict = runtime.sparse(projection)
    t, dt = heat_nodes(freq.min(), spacing)
    heat = [Heat(x, period, t, xs, xp) for x in axes]
    accum = xp.zeros((count**3, 3, 3))
    matrix = xp.empty((dim, dim))
    probe = xp.empty((3, count**3, dim))
    with runtime.errors():
        for k, weight in zip(freq, weights * cutoff / (2 * np.pi), strict=True):
            w = xp.asarray(np.exp(-t * k * k) * dt)
            for a, r in spans(blocks):
                for b, s in spans(blocks):
                    if r.start < s.start:
                        break
                    value = coupling(heat, a, b, k, w)
                    matrix[r, s] = value
                    if a != b:
                        matrix[s, r] = value.T
            if tilt:
                lower = runtime.factor(restrict @ (restrict @ matrix).T)
            else:
                lower = runtime.factor(
                    matrix if idx is None else matrix[idx[:, None], idx]
                )
            for magnetic in (False, True):
                for i in range(3):
                    detector = Block(i, (slice(0, count),) * 3, True)
                    for b, s in spans(blocks):
                        probe[i, :, s] = coupling(heat, detector, b, k, w, magnetic)
                rhs = probe if idx is None else probe[:, :, idx]
                source = (
                    restrict @ rhs.reshape(-1, dim).T
                    if tilt
                    else rhs.reshape(-1, active).T
                )
                solved = runtime.whiten(lower, source).T.reshape(3, count**3, active)
                y = solved.transpose(1, 0, 2)
                accum += (-weight if magnetic else weight) * (y @ y.swapaxes(1, 2))
                del y, solved
            del lower
    runtime.sync()
    return stress_tensor(runtime.host(accum)), {
        "edges": active,
        "shape": [len(x) for x in axes],
    }
