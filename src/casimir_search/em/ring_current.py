"""Independent Fourier body-of-revolution PMCHWT, infinite exterior.

Tangential meridian hats and azimuthal pulses. No waveguide truncation,
radial meshing, propagation or pressure reconstruction.
"""

from functools import lru_cache

import numpy as np

from .bore import shape
from .films import dispersion
from .passage import SI, L, rule
from .runtime import CPU


def contour(name, hole, h):
    # Arc-length interpolation retains both cap corners and all bore junctions.
    a = hole / 2
    z = np.linspace(-184.5, 184.5, 4097)
    if name == "sphere":
        lip = np.sqrt(167.5**2 - a * a)
        z = np.unique(np.r_[z, lip, -lip])
    A, B = shape(name, hole, z)
    if np.any(A >= B):
        raise ValueError("A single connected body with positive thickness is required")
    pts = np.column_stack([A, z])
    coarse = np.array([[A[-1], 184.5], [215, 184.5], [215, -184.5], [A[0], -184.5]])

    def cut(p):
        s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
        u = np.linspace(0, s[-1], 1 + int(np.ceil(s[-1] / h)))[:-1]
        return np.column_stack([np.interp(u, s, x) for x in p.T])

    parts = [pts]
    if name == "sphere":
        parts = [pts[z <= -lip], pts[abs(z) <= lip], pts[z >= lip]]
    return (
        np.vstack([cut(p) for p in parts + [coarse[i : i + 2] for i in range(3)]]) / 100
    )


def gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) * 0.5, w * 0.5


@lru_cache
def gpu_kernel(xp):
    return xp.ElementwiseKernel(
        "float64 diff,float64 radius,float64 k,raw float64 theta,raw float64 wt,raw float64 cm,raw float64 sm,int32 n",
        "float64 c1,float64 c2,float64 ss,float64 d1,float64 dd,float64 ds",
        """
        c1=c2=ss=d1=dd=ds=0.;
        if(diff>0.) {
          for(int i0=0;i0<n;i0++) {
            double b=theta[i0], co=1.-b, sn=sm[i0];
            double rr=diff+radius*b;
            double kr=k*sqrt(rr);
            double g=wt[i0]*exp(-kr)/sqrt(rr);
            double f=-g*(1.+kr)/rr;
            c1+=g*cm[i0]; c2+=g*cm[i0]*co; ss+=g*sn;
            d1+=f*cm[i0]; dd+=f*cm[i0]*b; ds+=f*sn;
          }
        }
        """,
        "azimuth",
    )


def moments(xp, d, r, k, theta, weight, cm, sm):
    if xp is not np:
        return gpu_kernel(xp)(d, r, k, theta, weight, cm, sm, len(theta))
    output = np.zeros((6, *d.shape), dtype=np.result_type(k, np.float64))
    for b, w, cc, ss in zip(theta, weight, cm, sm, strict=True):
        co = 1 - b
        rr = np.where(d > 0, d + r * b, 1)
        kr = k * np.sqrt(rr)
        g = np.where(d > 0, w * np.exp(-kr) / np.sqrt(rr), 0)
        f = -g * (1 + kr) / rr
        for o, p in zip(
            output,
            (g * cc, g * cc * co, g * ss, f * cc, f * cc * b, f * ss),
            strict=True,
        ):
            o += p
    return output


class Panel:
    def __init__(self, points, deg, angles, xp, m=1):
        self.xp = xp
        self.n = n = len(points)
        delta = np.roll(points, -1, axis=0) - points
        self.h = h = np.linalg.norm(delta, axis=1)
        direction = delta / h[:, None]
        self.delta = delta
        self.points = points
        x, w = gauss(deg)
        self.deg = deg
        y, w0 = gauss(angles)
        self.theta = xp.asarray(2 * np.sin(np.pi * y**2 / 2) ** 2)
        self.w = xp.asarray(y * w0)
        self.m = m
        self.cm = xp.asarray(np.cos(np.pi * m * y * y))
        self.sm = xp.asarray(np.sin(np.pi * m * y * y) * np.sin(np.pi * y * y))

        def pair(a, b, u, v, wt):
            l = points[a] + u[:, None] * delta[a]
            p = points[b] + v[:, None] * delta[b]
            r, z = l.T
            s, y = p.T
            t, f = direction[a].T
            g, j = direction[b].T
            return tuple(map(xp.asarray, (r, s, t, f, g, j, z - y, wt * h[a] * h[b])))

        ix = np.repeat(np.arange(n), deg)
        self.flat = pair(ix, ix, np.tile(x, n), np.tile(x, n), np.tile(w, n) / h[ix])
        # On coincident meridian panels use a Duffy split with edge grading.
        u, v = gauss(7)
        a, b = np.meshgrid(u, u)
        a = a.ravel()
        b = b.ravel()
        weight = np.outer(v, v).ravel() * a * 2 * b
        b = a * (1 - b * b)
        self.pair = pair(
            np.repeat(np.arange(n), len(a)),
            np.repeat(np.arange(n), len(a)),
            np.tile(a, n),
            np.tile(b, n),
            np.tile(weight, n),
        )

        def cardinal(y):
            return np.linalg.solve(np.vander(x).T, np.vander(y, deg).T).T

        self.card = xp.asarray(
            (cardinal(a)[:, :, None] * cardinal(b)[:, None, :]).reshape(len(a), -1)
        )
        self.index = xp.arange(n)[:, None] * deg + xp.arange(deg)
        I = np.eye(n)[ix]
        J = np.roll(I, 1, axis=1)
        self.T = xp.asarray(I + (J - I) * np.tile(x, n)[:, None])
        self.F = xp.asarray(I)
        self.div = xp.asarray(np.column_stack([(J - I) / h[ix, None], m * I]))

    def kernels(self, k, same):
        xp = self.xp
        if same:
            r, s, t, f, g, j, z, w = self.pair
        else:
            r, _, t, f, *_ = self.flat
            s, g, j = r, t, f
            r, t, f = (v[:, None] for v in (r, t, f))
            y = xp.asarray(
                (
                    self.points[:, 1, None]
                    + self.delta[:, 1, None] * gauss(self.deg)[0]
                ).ravel()
            )
            z = y[:, None] - y
            w = self.flat[-1][:, None] * self.flat[-1]
        d = (r - s) ** 2 + z**2
        c1, c2, ss, d1, dd, ds = moments(
            xp, d, 2 * r * s, k, self.theta, self.w, self.cm, self.sm
        )
        # A = k² vector single layer + dielectric-scaled divergence.
        # C = testing curl(single layer); its other off-diagonal block is -C_tp.T.
        return (
            w * c1,
            w * (t * g * c2 + f * j * c1),
            -w * s * t * ss,
            w * r * s * c2,
            w * ds * (g * (r * f - t * z) - j * t * s),
            w * s * ((t * z + (s - r) * f) * d1 + (r * f - t * z) * dd),
            -w * z * ds * r * s,
        )

    def assemble(self, k):
        xp = self.xp
        n = self.n
        D = self.kernels(k, False)
        self_values = self.kernels(k, True)
        ix = self.index
        # The reverse panel triangle exchanges test and trial. For unequal
        # components use the analytically swapped kernels as well.
        r, s, _, _, g, j, z, w = self.pair
        _, _, ss, d1, dd, _ = moments(
            xp, (r - s) ** 2 + z * z, 2 * r * s, k, self.theta, self.w, self.cm, self.sm
        )
        for i, (M, v) in enumerate(zip(D, self_values, strict=True)):
            dual = {
                2: -w * r * g * ss,
                5: w * r * ((-g * z + (r - s) * j) * d1 + (s * j + g * z) * dd),
            }.get(i)

            def put(u):
                return (u.reshape(n, -1) @ self.card).reshape(n, self.deg, self.deg)

            a = put(v)
            b = put(dual) if dual is not None else (-a if i in (4, 6) else a)
            M[ix[:, :, None], ix[:, None, :]] = a + b.swapaxes(-1, -2)
        div, tt, tp, pp, ct, cp, cf = D
        V = self.div.T @ div @ self.div
        T, F = self.T, self.F

        def blocks(a, b, c, sgn):
            top = xp.concatenate([T.T @ a @ T, T.T @ b @ F], axis=1)
            bot = xp.concatenate([sgn * top[:, n:].T, F.T @ c @ F], axis=1)
            return xp.concatenate([top, bot])

        return V, blocks(tt, tp, pp, 1), blocks(ct, cp, cf, -1)

    def source(self, k, z):
        xp = self.xp
        r, _, t, f, _, _, _, w = (a[:, None] for a in self.flat)
        y = xp.asarray(
            (
                self.points[:, 1, None] + self.delta[:, 1, None] * gauss(self.deg)[0]
            ).ravel()
        )
        d = y[:, None] - xp.asarray(z)[None, :] / 100
        x = xp.sqrt(r * r + d * d)
        u = k * x
        G = np.sqrt(np.pi) * w * xp.exp(-u) / (4 * np.pi * x)
        A = G * (1 + u + u * u) / x**2
        B = -G * (3 + 3 * u + u * u) * r / x**4
        C = -k * G * (1 + u) / x**2

        def basis(a, b):
            return xp.concatenate([self.T.T @ a, self.F.T @ (r * b)])

        p = basis(t * A + B * (t * r + f * d), -A)
        q = basis(C * (t * d - f * r), -C * d)
        return p, q


def axial(points, z, n, cut, angles, deg, runtime=CPU, metal="Al", T=0):
    xp = runtime.xp
    p = Panel(points, deg, angles, xp)
    field = 0.0
    with runtime.errors():
        for freq, w in zip(*rule(n, cut, T), strict=True):
            k = max(freq, 0.0003)
            V, G, C = p.assemble(k)
            a, b = p.source(k, z)
            A = V + k * k * G
            if metal == "PEC":
                rhs = xp.concatenate([a, b], axis=1)
            else:
                q2 = k * k + (dispersion(freq, L, metal)[0] if freq else k * k * 1e4)
                W, H, J = p.assemble(float(np.sqrt(q2)))
                A += k * k * (W / q2 + H)
                B = V + W + k * k * G + q2 * H
                C = k * (C + J)
                A = xp.concatenate(
                    [xp.concatenate([A, C], axis=1), xp.concatenate([C.T, -B], axis=1)]
                )
                rhs = xp.concatenate(
                    [xp.concatenate([a, -b], axis=1), xp.concatenate([b, -a], axis=1)]
                )
            y = xp.linalg.solve(A, rhs)
            val = (rhs * y).sum(axis=0).reshape(2, -1)
            field += 2 * SI * w / np.pi * (val[0] - val[1])
    out = runtime.host(field)
    if not np.isfinite(out).all():
        raise ArithmeticError("Invalid surface result")
    return out
