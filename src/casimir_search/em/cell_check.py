"""Independent pointwise transmission matching on a Fibonacci sphere.
Use scaled Bessel functions and least squares instead of angular testing.
"""

import numpy as np
from scipy.special import ive, kve

from .bloch import harmonics, modes
from .device_geometry import free


class Collocation:
    def __init__(self, a, b, L, n, runtime):
        self.xp = xp = runtime.xp
        phi = np.arange(n) * 2.399963229728653
        z = 1 - (2 * np.arange(n) + 1) / n
        x, y = np.sqrt(1 - z * z) * np.array([np.cos(phi), np.sin(phi)])
        p = np.stack([x, y, z], axis=1)
        self.r = free(p, a, b, 0)[:, None]
        gradient = (
            2 * a * p**3 + 27 * b * p * np.roll(p, 1, 1) ** 2 * np.roll(p, 2, 1) ** 2
        )
        norm = p - (gradient - (p * gradient).sum(1)[:, None] * p) / self.r
        norm /= np.linalg.norm(norm, axis=1)[:, None]
        U = np.cross(norm, np.eye(3)[np.argmin(abs(norm), 1)])
        U /= np.linalg.norm(U, axis=1)[:, None]
        axes = np.stack([U, np.cross(norm, U)], axis=1)
        Y, Z, X = harmonics(L, p, True)
        self.Y = xp.asarray(Y)
        self.l = modes(L)[0]
        self.L = L

        def project(v):
            return xp.asarray(axes @ v.transpose(0, 2, 1))

        self.X = project(X)
        self.Z = project(Z)
        self.R = project(
            (np.sqrt(self.l * (self.l + 1)) * Y)[:, :, None] * p[:, None, :]
        )
        self.volume = float(np.mean(self.r**3) * 4 * np.pi / 3)

    def ls(self, M, rhs):
        xp = self.xp
        norm = xp.linalg.norm(M, axis=0)
        q, r = xp.linalg.qr(M / norm)
        return xp.linalg.solve(r, q.T @ rhs) / norm[:, None]

    def static(self):
        xp = self.xp
        x = xp.asarray(2 * self.r)
        l = xp.asarray(self.l)
        reg = xp.column_stack([self.Y * x**l, xp.ones(len(x))])
        return -xp.diag(self.ls(reg, self.Y * x ** (-1 - l))[:-1]) * l / (l + 1)

    def waves(self, z, km, R, out):
        xp = self.xp
        x = km * self.r * 2 * R
        l = np.arange(1, self.L + 1)
        b = km / 2
        fun = kve if out else ive
        f = fun(l + 0.5, x)
        amp = f / fun(l + 0.5, b) * np.sqrt(b / x) * np.exp((b - x) if out else (x - b))
        d = l + 1 + (-1 if out else 1) * x * fun(l + 1.5, x) / f
        amp = xp.asarray(amp[:, self.l - 1])[:, None]
        d = xp.asarray(d[:, self.l - 1])[:, None]
        A = (self.X * amp).reshape(-1, len(self.l))
        B = ((self.R + d * self.Z) * amp / xp.asarray(x)[:, None]).reshape(
            -1, len(self.l)
        )
        return xp.vstack([xp.hstack([A, B]), xp.hstack([-B, A]) * (km / z)])

    def match(self, z, km, S):
        xp = self.xp
        reg = self.waves(z, z, 0.5, False)
        outer = self.waves(z, z, S, True)
        source = self.waves(z, z, 0.5, True)
        inside = xp.hstack([self.waves(z, km, 0.5, o) for o in (False, True)])
        outside = xp.hstack([self.waves(z, km, S, o) for o in (False, True)])
        zero = xp.zeros_like(reg)
        M = xp.vstack(
            [xp.hstack([reg, inside, zero]), xp.hstack([zero, outside, outer])]
        )
        data = self.ls(M, xp.vstack([source, zero]))
        return xp.diag(data[: reg.shape[1]]).reshape(2, -1)
