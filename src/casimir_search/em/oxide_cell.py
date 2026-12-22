"""One additional homothetic dielectric layer for freeform cells."""

import numpy as np

from .aluminum import sapphire
from .bloch import slopes
from .cell_modes import Galerkin, directions
from .runtime import CPU


class Oxide(Galerkin):
    def __init__(self, shape, L, n, nm, oxide):
        super().__init__(shape, L, n, CPU)
        self.nm = nm
        self.R = 0.5 + oxide / nm
        p, _, (_, Z, _) = directions(L, n)
        eps = 2e-6
        grad = np.column_stack(
            [(shape(p + eps * e) - shape(p - eps * e)) / (2 * eps) for e in np.eye(3)]
        )
        self.angular = (
            np.einsum("ijk,ik->ij", Z, grad)
            * np.sqrt(self.ell * (self.ell + 1))
            / self.r
        )

    def static(self):
        # Potential up to a constant and dielectric displacement flux. The
        # metal is equipotential and no net charge is assigned to it.
        Y = self.Y
        P = Y.T * self.w
        eps = sapphire(0, self.nm * 1e-9)

        def face(R, l):
            amp = (2 * R * 2 * self.r) ** l
            return P @ (Y * amp), P @ ((Y * l - self.angular) * amp)

        A, B = face(0.5, self.ell)
        C, D = face(0.5, -self.ell - 1)
        E = face(self.R, self.ell)[0]
        F = face(self.R, -self.ell - 1)[0]
        zero = np.zeros_like(A)
        M = np.block([[A, -A, -C], [B, -eps * B, -eps * D], [zero, E, F]])
        out = np.linalg.solve(M, np.vstack([C, D, zero]))
        return -np.diag(out[: len(A)]) * self.ell / (self.ell + 1)

    def match(self, z, km, S):
        S += self.R - 0.5
        R = self.R
        ko = z * np.sqrt(sapphire(z, self.nm * 1e-9))

        def pair(u, r):
            b, g = slopes(np.arange(1, self.L + 1), u * 0.5)[2:]
            return self.traces(z, u, r, b, False), self.traces(z, u, r, g, True)

        reg, out = pair(z, 0.5)
        ext = pair(z, S)[1]
        A, B = pair(ko, 0.5)
        C, D = pair(ko, R)
        E, F = pair(km, R)
        G, H = pair(km, S)
        O = np.zeros_like(reg)
        M = np.block(
            [[reg, -A, -B, O, O, O], [O, C, D, -E, -F, O], [O, O, O, G, H, -ext]]
        )
        norm = np.max(abs(M), axis=0)
        coef = np.linalg.solve(M / norm, np.vstack([out, O, O])) / norm[:, None]
        return np.diag(coef[: reg.shape[1]]).reshape(2, -1)
