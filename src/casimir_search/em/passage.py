"""Finite annular Maxwell guides, discrete in radius, continuous along z.

Length inputs in nm. Internal unit 100 nm. Tangential E and magnetic flux
are conjugate port variables. Empty lead subtraction is spectral.
"""

import numpy as np
from scipy.constants import c, hbar
from scipy.constants import e as charge
from scipy.constants import k as kb

from .aluminum import sapphire
from .films import METALS, dispersion

L = 1e-7
SI = hbar * c / L**4


def trans(a):
    return a.swapaxes(-1, -2)


def sym(a):
    return (a + trans(a)) * 0.5


def inv(a):
    return sym(np.linalg.inv(a))


def rule(n, cut, T=0):
    if not T:
        x, w = np.polynomial.legendre.leggauss(n)
        u = (x + 1) * 0.5
        return cut * u**2, w * cut * u
    step = 2 * np.pi * kb * T * L / (hbar * c)
    k = np.arange(0, cut, step)
    w = np.full_like(k, step)
    w[0] *= 0.5
    # Positive Gauss rule for the discrete measure after resolving low orders.
    if len(k) <= n + 6:
        return k, w
    a = k[6:]
    v = np.ones_like(a) / np.sqrt(len(a))
    prev = 0
    M = np.zeros((n, n))
    for j in range(n):
        q = a * v - prev
        M[j, j] = v @ q
        q -= M[j, j] * v
        if j + 1 < n:
            b = M[j, j + 1] = M[j + 1, j] = np.linalg.norm(q)
            prev, v = b * v, q / b
    t, u = np.linalg.eigh(M)
    return np.r_[k[:6], t], np.r_[w[:6], step * len(a) * u[0] ** 2]


def bath(T):
    return np.pi**2 / 15 * (kb * T) ** 4 / (hbar * c) ** 3


def average(edges, lo, hi):
    return np.maximum(
        0, np.minimum(edges[1:], hi) ** 2 - np.maximum(edges[:-1], lo) ** 2
    ) / np.diff(edges**2)


def interpolate(x, r, even=False):
    if even:
        x, r = x**2, r**2
    i = np.clip(np.searchsorted(x, r), 1, len(x) - 1)
    f = (r - x[i - 1]) / (x[i] - x[i - 1])
    return np.eye(len(x))[i] * f[:, None] + np.eye(len(x))[i - 1] * (1 - f[:, None])


class Section:
    """Mimetic grad/curl pair with a PEC truncation at the outermost radius."""

    def __init__(self, r, m):
        self.m = m
        self.r = r = np.asarray(r) / 100
        x = self.mid = (r[1:] + r[:-1]) / 2
        w = self.edge = np.sqrt(x * np.diff(r))
        self.dual = y = np.r_[0, x, r[-1]]
        d = np.sqrt(np.diff(y**2) / 2)
        start = int(m != 0)
        self.node = d[start:-1]
        self.phi = d[1:-1]
        grad = np.diff(np.eye(len(r)), axis=0) / np.diff(r)[:, None]
        g = grad[:, start:-1] * w[:, None] / self.node
        self.G = np.vstack(
            [g, m * np.eye(len(r) - 2, len(self.node), 1 - start) / r[1:-1, None]]
        )
        self.H = np.hstack(
            [
                -np.diag(m / x),
                grad[:, 1:-1] * r[None, 1:-1] * w[:, None] / (x[:, None] * self.phi),
            ]
        )
        # Orthogonal transverse gradient and curl sectors.
        s, U = np.linalg.eigh(self.G.T @ self.G)
        t, V = np.linalg.eigh(self.H @ self.H.T)
        keep = t > 1e-10
        self.n = len(s)
        self.Q = np.column_stack(
            [self.G @ U / np.sqrt(s), self.H.T @ V[:, keep] / np.sqrt(t[keep])]
        )
        self.val = np.r_[s, t[keep]]
        assert self.Q.shape == (len(self.val),) * 2

    def ports(self, k, contrast, inner, outer, oxide=0, shift=0):
        """One two-ended exact transfer per layer via positive admittances."""
        a = np.array(inner)[:, None] / 100
        b = np.array(outer)[:, None] / 100

        def frac(y):
            s = 0.0 if shift == "hydro" else shift / 100
            f = average(y, a + s, b - s)
            return f, average(y, a - oxide / 100, b + oxide / 100) - average(y, a, b)

        f, o = frac(self.dual)
        g, p = frac(self.r)
        start = int(self.m != 0)
        f, o = f[:, start:-1], o[:, start:-1]
        ft, ot = [np.column_stack([l, h[:, 1 - start :]]) for l, h in [(g, f), (p, o)]]
        e = sapphire(k, L)
        # Radial E is normal to a radial material interface.
        extra = 0.0
        if shift == "hydro":
            # Thin longitudinal layer limit for the normal radial component.
            wp, f0, gamma, poles = METALS["Al"]
            xi = k * hbar * c / (L * charge)
            bound = 1 + sum(
                fj * wp**2 / (wj**2 + xi * (xi + gj)) for fj, gj, wj in poles
            )
            ell = (
                hbar
                * 1.5e6
                / (L * charge * np.sqrt(xi * (xi + gamma) + f0 * wp**2 / bound))
            )
            extra = np.zeros_like(g)
            for x in (a, b):
                idx = np.searchsorted(self.r, x[:, 0], side="right") - 1
                extra[np.arange(len(x)), idx] += (
                    ell * (1 / bound - 1 / (1 + contrast)) / np.diff(self.r)[idx]
                )
        er = 1 / (1 - g * contrast / (1 + contrast) - p * (1 - 1 / e) + extra)
        et = 1 + contrast * ft + ot * (e - 1)
        et[:, : len(self.mid)] = er
        ez = 1 + contrast * f + o * (e - 1)
        q = np.sqrt(k * k + self.val)
        D = np.sqrt(q / k)
        D[self.n :] = 1 / D[self.n :]
        v = self.Q * D
        u = self.Q / D
        A = np.broadcast_to(np.diag(q), (len(a), len(q), len(q))).copy()
        g = self.G.T @ u[:, : self.n]
        A[:, : self.n, : self.n] = (
            k * (u[:, : self.n].T @ u[:, : self.n])
            + g.T @ (g * (1 / ez)[:, :, None]) / k
        )
        B = np.diag(q) + k * v.T @ (v * (et - 1)[:, :, None])
        return q, v, u, A, B

    def sample(self, r, k, v, u):
        """Axis regularity. At m=1 the two transverse variances coincide on axis."""
        r = np.atleast_1d(r) / 100
        i = len(self.mid)
        m = self.m
        a = interpolate(self.mid, r, True) / self.edge
        b = interpolate(self.r[1:-1], r, True) / self.phi
        d = interpolate(self.r[int(m != 0) : -1], r, True) / self.node
        er, ep, ez = a @ v[:i], b @ v[i:], d @ (self.G.T @ u) / k
        br, bp, bz = -b @ u[i:], a @ u[:i], a @ (self.H @ v) / k
        axis = r == 0
        if m == 1:
            ep[axis] = er[axis]
            br[axis] = -bp[axis]
        else:
            for field in [er, ep, br, bp]:
                field[axis] = 0
        if m:
            ez[axis] = bz[axis] = 0
        return er, ep, ez, br, bp, bz


def slab(A, B, h):
    C = np.linalg.cholesky(A)
    t, U = np.linalg.eigh(sym(trans(C) @ B @ C))
    if t.min() <= 0:
        raise ArithmeticError("Nonpositive transverse spectrum")
    p = np.sqrt(t)
    Z = np.linalg.solve(trans(C), U) * np.sqrt(p[:, None, :])
    a = np.exp(-p * np.asarray(h)[:, None])
    return (Z * ((1 + a * a) / (1 - a * a))[:, None, :]) @ trans(Z), (
        Z * (2 * a / (1 - a * a))[:, None, :]
    ) @ trans(Z)


def walk(diag, cross, lead, count):
    y = lead
    out = [y]
    for _ in range(count):
        for d, b in zip(diag, cross, strict=True):
            y = sym(d - b @ inv(d + y) @ b)
            out.append(y)
    return np.array(out)


def infinite_cell(d, b):
    """Eliminate identical cells on each side by Schur doubling."""
    a, c, t = d[0], d[0], b[0]
    for v, w in zip(d[1:], b[1:], strict=True):
        M = inv(c + v)
        a, c, t = sym(a - t @ M @ t.T), sym(v - w @ M @ w), t @ M @ w
    for _ in range(20):
        M = inv(a + c)
        a, c, t = sym(a - t @ M @ t.T), sym(c - t.T @ M @ t), t @ M @ t
        if abs(t).max() < 1e-11:
            return c, a
    raise ArithmeticError("Periodic tails did not decouple")


def components(X, Y, Z, basis, axis_only):
    er, ep, ez, br, bp, bz = basis

    def proj(a, M, b):
        return ((a @ M) * b).sum(-1)

    e = -proj(er, X, er)
    b = proj(bp, Y, bp)
    if axis_only:
        return (2 * (e + b))[..., None]
    return np.stack(
        [
            e,
            -proj(ep, X, ep),
            -proj(ez, Y, ez),
            proj(er, Z, -ez),
            proj(br, Y, br),
            b,
            proj(bz, X, bz),
            proj(bz, Z, br),
        ],
        axis=-1,
    )


def spectral(
    section, k, contrast, profile, count, radii, outside, axis_only, oxide=0, shift=0
):
    widths, a, b = profile
    q, v, u, A, B = section.ports(k, contrast, a, b, oxide, shift)
    basis = section.sample(radii, k, v, u)
    I = np.eye(len(q))
    d, b = slab(A, B, np.asarray(widths) / 100)
    if count == 0:
        if len(outside):
            raise ValueError("Periodic channels have no exterior leads")
        left, right = infinite_cell(d, b)
    else:
        left = right = I
    l = walk(d, b, left, count or 1)
    r = walk(d[::-1], b[::-1], right, count or 1)[::-1]
    M = inv(l + r)
    X = M - I * 0.5
    Z = M @ l - I * 0.5
    Y = I * 0.5 - sym(l @ M @ r)
    fields = components(X, Y, Z, basis, axis_only)
    if count == 0:
        return fields, np.empty(0)
    p = q[:, None] + q
    a = np.exp(-np.asarray(outside)[:, None, None] / 100 * p)

    def lead(x, sign):
        f = x * a
        return components(f, f, f * sign, basis, axis_only)

    # Integrate each exterior pair of vacuum modes to infinity analytically.
    def tail(x):
        er, ep, _, br, bp, _ = basis
        return sum(((t @ (x / p)) * t).sum(-1) * 100 for t in (br, bp)) - sum(
            ((t @ (x / p)) * t).sum(-1) * 100 for t in (er, ep)
        )

    ans = np.concatenate([lead(X[0], 1)[::-1], fields, lead(X[-1], -1)])
    return ans, np.array([tail(X[0]), tail(X[-1])])


def solve(
    section,
    profile,
    n,
    cut,
    count=1,
    T=0,
    metal="Al",
    radii=(0,),
    outside=(),
    axis_only=True,
    oxide=0,
    shift=0,
):
    result = tails = 0.0
    k, w = rule(n, cut, T)
    for z, weight in zip(k, w, strict=True):
        freq = max(z, 0.0003)
        if metal == "vacuum":
            contrast = 0.0
        elif metal == "PEC":
            contrast = 1e8
        elif z == 0:
            contrast = 1e4
        else:
            contrast = dispersion(z, L, metal)[0] / z**2
        f, t = spectral(
            section,
            freq,
            contrast,
            profile,
            count,
            radii,
            outside,
            axis_only,
            oxide,
            shift,
        )
        factor = weight * freq * SI * (1 if section.m == 0 else 2) / (2 * np.pi**2)
        result += f * factor
        tails += t * factor
    if not np.isfinite(result).all():
        raise ArithmeticError("Invalid Maxwell solution")
    return result, tails
