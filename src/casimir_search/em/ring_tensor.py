"""Off-axis dyadic probes for the Fourier current formulation."""

from functools import lru_cache

import numpy as np

from .films import dispersion
from .passage import SI, L, rule
from .ring_current import Panel, gauss
from .runtime import CPU


@lru_cache
def source_kernel(xp):
    return xp.ElementwiseKernel(
        "float64 r,float64 t,float64 f,float64 d,float64 a,float64 k,raw float64 ang,raw float64 weights,int32 n",
        ",".join(
            "float64 " + s
            for s in [
                "ar",
                "ap",
                "az",
                "br",
                "bp",
                "bz",
                "cr",
                "cp",
                "cz",
                "dr",
                "dp",
                "dz",
            ]
        ),
        """
        ar=ap=az=br=bp=bz=cr=cp=cz=dr=dp=dz=0.;
        for(int j=0;j<n;++j) {
            double co=ang[4*j],si=ang[4*j+1],cm=ang[4*j+2],sm=ang[4*j+3];
            double x=r*co-a,y=r*si,h=r-a*co;
            double R2=x*x+y*y+d*d, u=k*sqrt(R2);
            double G=weights[j]*exp(-u)/(sqrt(R2)*R2);
            double A=G*(1+u+u*u), B=-G*(3+3*u+u*u)/R2,C=-k*G*(1+u);
            double P=B*(t*h+f*d), Q=B*a*si;
            ar+=cm*(A*t*co+P*x); ap-=sm*(A*t*si+P*y); az+=cm*(A*f+P*d);
            br+=sm*(-A*si+Q*x); bp+=cm*(A*co+Q*y); bz+=sm*Q*d;
            cr-=sm*C*si*(t*d-f*r); cp+=cm*C*(-t*co*d+f*x); cz-=sm*C*t*(a*si);
            dr+=cm*C*co*d; dp+=sm*C*si*d; dz-=cm*C*h;
        }
        """,
        "dyadic_probes",
    )


def source(p, k, rz, n):
    xp = p.xp
    r, _, t, f, _, _, _, w = (a[:, None] for a in p.flat)
    y = xp.asarray(
        (p.points[:, 1, None] + p.delta[:, 1, None] * gauss(p.deg)[0]).ravel()
    )
    a, z = xp.asarray(rz).T / 100
    d = y[:, None] - z
    u, w0 = gauss(n)
    theta = np.pi * u
    ang = np.column_stack(
        [np.cos(theta), np.sin(theta), np.cos(p.m * theta), np.sin(p.m * theta)]
    )
    weights = w0 / (2 * np.sqrt(np.pi) * (1 if p.m else np.sqrt(2)))
    if xp is np:
        arr = np.zeros((12, *d.shape))
        for (co, si, cm, sm), g in zip(ang, weights, strict=True):
            x = r * co - a
            vec = np.stack(np.broadcast_arrays(x, r * si, d))
            R = np.linalg.norm(vec, axis=0)
            b = k * R
            G = g * np.exp(-b) / R**3
            for i, base in enumerate([[t * co, t * si, f], [-si, co, 0]]):
                direction = np.broadcast_to(
                    np.array(base) if not i else np.array(base)[:, None, None],
                    vec.shape,
                )
                A = G * (
                    (1 + b + b * b) * direction
                    - vec * (3 + 3 * b + b * b) * (direction * vec).sum(0) / R**2
                )
                C = -k * G * (1 + b) * np.cross(direction, vec, axis=0)
                arr[3 * i : 3 * i + 3] += (
                    np.array(([cm, -sm, cm], [sm, cm, sm])[i])[:, None, None] * A
                )
                arr[6 + 3 * i : 9 + 3 * i] += (
                    np.array(([-sm, cm, -sm], [cm, sm, cm])[i])[:, None, None] * C
                )
    else:
        arr = source_kernel(xp)(
            r, t, f, d, a, k, xp.asarray(ang), xp.asarray(weights), n
        )

    def project(i):
        s = xp.concatenate(arr[i : i + 3], axis=1)
        b = xp.concatenate(arr[i + 3 : i + 6], axis=1)
        return xp.concatenate([p.T.T @ (w * s), p.F.T @ (w * r * b)])

    a, b = project(0), project(6)
    sign = xp.repeat(xp.asarray([-1, 1, -1]), len(rz))
    return xp.concatenate(
        [xp.concatenate([a, b], axis=1), xp.concatenate([b * sign, a * sign], axis=1)]
    )


def term(points, rz, m, n, cut, angles, deg, probe, runtime=CPU):
    xp = runtime.xp
    p = Panel(points, deg, angles, xp, m)
    total = 0.0
    with runtime.errors():
        for k, w in zip(*rule(n, cut), strict=True):
            V, G, C = p.assemble(k)
            q2 = k * k + dispersion(k, L, "Al")[0]
            W, H, J = p.assemble(float(np.sqrt(q2)))
            A = V + k * k * (G + W / q2 + H)
            B = V + W + k * k * G + q2 * H
            C = k * (C + J)
            system = xp.concatenate(
                [xp.concatenate([A, C], axis=1), xp.concatenate([C.T, -B], axis=1)]
            )
            Y = source(p, k, rz, probe)
            X = xp.linalg.solve(system, Y)
            Z = (X * Y).sum(axis=0).reshape(2, 3, len(rz))
            X = X.reshape(len(X), 2, 3, len(rz))
            Y = Y.reshape(X.shape)
            rzterm = (X[:, :, 0] * Y[:, :, 2]).sum(axis=0)
            total += w * SI / np.pi * xp.concatenate([Z, rzterm[:, None, :]], axis=1)
    result = runtime.host(total)
    result[1] *= -1
    if not np.isfinite(result).all():
        raise ArithmeticError("Invalid tensor")
    return result.transpose(2, 0, 1).reshape(len(rz), 8)
