"""Experimental implicit solids on a Cartesian lattice, negative inside.

The extraction step deliberately has no physics or optimization dependencies.
A zero crossing is a boundary. A change of sign can create or remove a body.
"""

from dataclasses import dataclass
from itertools import permutations, product

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .mesh import Surface


@dataclass(frozen=True)
class LevelSet:
    values: np.ndarray
    origin: tuple[float, float, float]
    spacing: float

    def __post_init__(self):
        a = np.array(self.values, dtype=float, copy=True)
        if a.ndim != 3 or min(a.shape) < 2 or not np.isfinite(a).all():
            raise ValueError("Expected finite 3D nodal values")
        if not (
            0 < self.spacing < np.inf
            and np.shape(self.origin) == (3,)
            and np.isfinite(self.origin).all()
        ):
            raise ValueError("Invalid spatial lattice")
        a.setflags(write=False)
        object.__setattr__(self, "values", a)
        object.__setattr__(self, "origin", tuple(map(float, self.origin)))

    @classmethod
    def sample(cls, fn, half_width, cells):
        if not 0 < half_width < np.inf or not 2 <= cells <= 256:
            raise ValueError("Invalid sampling domain")
        a = np.linspace(-half_width, half_width, cells + 1)
        x, y, z = np.meshgrid(a, a, a, indexing="ij", sparse=True)
        return cls(
            np.broadcast_to(fn(x, y, z), (cells + 1,) * 3),
            (-half_width,) * 3,
            2 * half_width / cells,
        )

    def combine(self, other, operation):
        if (self.origin, self.spacing, self.values.shape) != (
            other.origin,
            other.spacing,
            other.values.shape,
        ):
            raise ValueError("Level sets need identical grids")
        if operation == "union":
            a = np.minimum(self.values, other.values)
        elif operation == "difference":
            a = np.maximum(self.values, -other.values)
        elif operation == "intersection":
            a = np.maximum(self.values, other.values)
        else:
            raise ValueError("Unknown Boolean operation")
        return LevelSet(a, self.origin, self.spacing)

    def perturb(self, delta):
        """Add a finite scalar or one offset per lattice node."""
        if np.shape(delta) not in ((), self.values.shape):
            raise ValueError("Invalid perturbation")
        return LevelSet(self.values + delta, self.origin, self.spacing)

    def surfaces(self, *, max_faces=12544):
        """March six consistently split tetrahedra per cut cell.

        Closed interfaces only. Reject exact nodal ties so an ambiguous pinch
        cannot silently create duplicate triangles. Shift the level explicitly.
        """
        a = self.values
        if np.any(a == 0):
            raise ValueError("A zero lies on a node. Offset the level explicitly")
        if any(np.any(np.take(a, [0, -1], axis=axis) < 0) for axis in range(3)):
            raise ValueError("The material intersects the grid boundary")
        inside = a < 0
        mask = np.zeros(np.array(a.shape) - 1, dtype=bool)
        for corner in product(range(2), repeat=3):
            block = tuple(
                slice(k, k + n) for k, n in zip(corner, mask.shape, strict=True)
            )
            mask |= inside[block] != inside[:-1, :-1, :-1]
        offsets = [
            np.vstack(
                (
                    np.zeros(3, dtype=int),
                    np.cumsum(np.eye(3, dtype=int)[list(perm)], axis=0),
                )
            )
            for perm in permutations(range(3))
        ]
        coords = []
        vertices = {}
        faces = []

        def vertex(i, j):
            key = (i, j) if i < j else (j, i)
            if key not in vertices:
                t = a[i] / (a[i] - a[j])
                p = (1 - t) * np.array(i) + t * np.array(j)
                vertices[key] = len(coords)
                coords.append(self.origin + self.spacing * p)
            return vertices[key]

        for base in np.argwhere(mask):
            for tetra in offsets:
                corners = [tuple(x) for x in base + tetra]
                lo = [x for x in corners if inside[x]]
                hi = [x for x in corners if not inside[x]]
                if not lo or not hi:
                    continue
                if len(lo) > len(hi):
                    lo, hi = hi, lo
                if len(lo) == 1:
                    faces.append([vertex(lo[0], x) for x in hi])
                else:
                    p, q, r, s = [vertex(i, j) for i in lo for j in hi]
                    faces.extend([[p, q, s], [p, s, r]])
                if len(faces) > max_faces:
                    raise ValueError("Face budget exceeded")
        if not faces:
            return []
        return _components(np.asarray(coords), np.asarray(faces))


def _components(vertices, faces):
    edges = np.sort(
        np.stack((faces, np.roll(faces, 1, axis=1)), axis=2).reshape(-1, 2), axis=1
    )
    pairs, counts = np.unique(edges, axis=0, return_counts=True)
    if np.any(counts != 2):
        raise ValueError("Non-manifold or open boundary")
    graph = coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(vertices),) * 2)
    n, labels = connected_components(graph, directed=False)
    return [Surface(vertices[faces[labels[faces[:, 0]] == i]]) for i in range(n)]
