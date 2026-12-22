"""Two finite, homothetic interfaces. Galerkin matching of tangential
E and curl E on radial graphs. Only angular means on interior balls.
"""

from functools import lru_cache

import numpy as np
from scipy.constants import c, hbar, k
from scipy.linalg import eigh_tridiagonal

from .bloch import harmonics, modes, slopes
from .films import dispersion
from .runtime import CPU


def thermal(nm, T, cut, N):
    """Integrate over the positive discrete Matsubara measure by Lanczos."""
    step = 2 * np.pi * k * T * nm * 1e-9 / (hbar * c)
    z = np.arange(step, cut, step)
    if N >= len(z):
        return z, step * np.ones(len(z)), step
    a = z[4:]
    v = np.ones_like(a) / np.sqrt(len(a))
    Q = []
    diag = []
    off = []
    for _ in range(N - 4):
        Q.append(v)
        w = a * v
        diag.append(v @ w)
        w -= np.array(Q).T @ (np.array(Q) @ w)
        off.append(np.linalg.norm(w))
        v = w / off[-1]
    x, V = eigh_tridiagonal(diag, off[:-1])
    return np.r_[z[:4], x], step * np.r_[np.ones(4), len(a) * V[0] ** 2], step


@lru_cache(maxsize=10)
def directions(L, n):
    x, w = np.polynomial.legendre.leggauss(n)
    phi = np.arange(2 * n) * np.pi / n
    p = np.column_stack(
        [(np.sqrt(1 - x * x)[:, None] * f(phi)).ravel() for f in (np.cos, np.sin)]
        + [np.repeat(x, len(phi))]
    )
    return p, np.repeat(w * np.pi / n, 2 * n), harmonics(L, p, True)


class Galerkin:
    def __init__(self, shape, L, n, runtime):
        xp = runtime.xp
        self.xp = xp
        p, w, (Y, Z, X) = directions(L, n)
        self.L = L
        r = shape(p)
        if r.min() < 0.36 or r.max() > 1:
            raise ValueError("Check radial normalization")
        delta = 1e-6
        grad = np.column_stack(
            [
                (shape(p + delta * e) - shape(p - delta * e)) / (2 * delta)
                for e in np.eye(3)
            ]
        )
        grad = (grad - p * (grad * p).sum(1)[:, None]) / r[:, None]
        # Testing the pullback against spherical gradients and curls.
        tang = np.concatenate([X, Z], axis=1)
        test = tang + (tang * grad[:, None, :]).sum(2)[:, :, None] * p[:, None, :]
        self.test = xp.asarray(
            (test * w[:, None, None]).transpose(1, 0, 2).reshape(test.shape[1], -1)
        )
        self.r = xp.asarray(r[:, None])
        self.ell = xp.asarray(modes(L)[0])
        self.Y = xp.asarray(Y)
        self.w = xp.asarray(w)
        self.X = xp.asarray(X)
        self.Z = xp.asarray(Z)
        self.rad = (
            xp.asarray(Y[:, :, None] * p[:, None, :])
            * xp.sqrt(self.ell * (self.ell + 1))[None, :, None]
        )
        self.volume = float(w @ r**3 / 3)

    def static(self):
        xp = self.xp
        basis = self.Y.T * self.w
        x = 2 * self.r
        reg = basis @ (self.Y * x**self.ell)
        out = basis @ (self.Y / x ** (self.ell + 1))
        return -xp.diag(xp.linalg.solve(reg, out)) * self.ell / (self.ell + 1)

    def traces(self, z, km, R, outer, decay):
        xp = self.xp
        r = self.r * 2 * R
        x = r * km
        b = km * 0.5
        # Both metal amplitudes normalized at the SAME reference radius.
        # The scalar radial factor f=s_l(x)/x or e_l(x)/x.
        if decay:
            amp = xp.exp(b - x) * b / x
            h = x
        else:
            amp = xp.exp(x - b) * (-xp.expm1(-2 * x)) / (-np.expm1(-2 * b)) * b / x
            h = self.L + 50 + x
            slopes_in = []
            for j in range(self.L + 50, 1, -1):
                h = j + x * x / (j + h)
                if j <= self.L + 1:
                    slopes_in.append(h)
        values = []
        deriv = []
        for l in range(1, self.L + 1):
            if decay:
                h0 = outer[l - 2] if l > 1 else b
                amp = amp * (l + h) / (l + h0) * b / x
                h = l + x * x / (l + h)
                d = -h
            else:
                d = slopes_in.pop()
                amp = amp * (l + outer[l - 1]) / (l + d) * x / b
            values.append(amp)
            deriv.append(d)
        f = xp.concatenate(values, axis=1)[:, self.ell - 1]
        d = xp.concatenate(deriv, axis=1)[:, self.ell - 1]

        def matrix(A):
            return self.test @ A.transpose(0, 2, 1).reshape(-1, A.shape[1])

        X = matrix(f[..., None] * self.X)
        V = matrix((f / x)[..., None] * (self.rad + d[..., None] * self.Z))
        E = xp.concatenate([X, V], axis=1)
        C = xp.concatenate([-V, X], axis=1) * km / z
        return xp.concatenate([E, C], axis=0)

    def match(self, z, km, S, *, ports=False):
        xp = self.xp
        idx = np.arange(1, self.L + 1)
        b, g = slopes(idx, z * 0.5)[2:]
        a, j = slopes(idx, km * 0.5)[2:]
        reg = self.traces(z, z, 0.5, b, False)
        out = self.traces(z, z, 0.5, g, True)
        ext = self.traces(z, z, S, g, True)
        inside = xp.hstack(
            [self.traces(z, km, 0.5, a, False), self.traces(z, km, 0.5, j, True)]
        )
        outside = xp.hstack(
            [self.traces(z, km, S, a, False), self.traces(z, km, S, j, True)]
        )
        m = reg.shape[1]
        M = xp.vstack(
            [
                xp.hstack([reg, -inside, xp.zeros_like(reg)]),
                xp.hstack([xp.zeros_like(ext), outside, -ext]),
            ]
        )
        # Normalize columns before elimination. Large residuals still require
        # changing the angular resolution or rejecting the shape.
        norm = xp.max(xp.abs(M), axis=0)
        if ports:
            inc = self.traces(z, z, S, b, False)
            rhs = xp.vstack(
                [
                    xp.hstack([-out, xp.zeros_like(out)]),
                    xp.hstack([xp.zeros_like(out), inc]),
                ]
            )
            C = xp.linalg.solve(M / norm, rhs) / norm[:, None]
            return C[:m, m:], C[-m:, :m], C[-m:, m:]
        rhs = xp.vstack([out, xp.zeros_like(out)])
        coef = xp.linalg.solve(M / norm, rhs) / norm[:, None]
        return xp.diag(coef[:m]).reshape(2, -1)


def spectrum(shape, nm, t, L, n, N, cut, runtime=CPU, *, basis=None, material=None):
    z, w, step = thermal(nm, 300, cut, N)
    if basis is None:
        basis = Galerkin(shape, L, n, runtime)
    change = (
        dispersion(z, nm * 1e-9, "Al")[0]
        if material is None
        else material(z, nm * 1e-9)
    )
    km = np.sqrt(z * z + change)
    S = 0.5 + t / nm
    with runtime.errors():
        static = runtime.host(basis.static())
        waves = runtime.host(
            runtime.xp.stack([basis.match(u, v, S) for u, v in zip(z, km, strict=True)])
        )
    idx = modes(L)[0]
    B = np.eye(L)[idx - 1]
    return z, w, step, static @ B, waves.sum(1) @ B, basis.volume


def means(nm, radii, data):
    """Signed spherical averages for physical radii in nm."""
    z, w, step, dc, C, _ = data
    l = np.arange(1, len(dc) + 1)
    z = z[:, None]
    I, K, _, _ = slopes(l, z / 2)
    pref = hbar * c / (nm * 1e-9) ** 4
    result = []
    for rad in radii:
        r = rad / nm
        u, v, h, a = slopes(l, z * r)
        beta = u / v * K / I * np.exp(-2 * z * (0.5 - r))
        kernel = beta * (h * h - l * (l + 1) - (z * r) ** 2) / (h + a)
        p = -(kernel * C * w[:, None]).sum() - 0.5 * step * np.sum(
            dc * (2 * r) ** (2 * l + 1) * (l + 1) / (2 * l + 1)
        )
        result.append(
            pref
            * (
                3 * p / (8 * np.pi**2 * r**3)
                + np.pi**2 / 15 * (step / (2 * np.pi)) ** 4
            )
        )
    return np.array(result)
