"""Interior modified Maxwell Green functions via external fundamental solutions.

For each electric / magnetic point source cancel its tangential electric
trace at exact surface nodes. The reaction is represented by external
dipoles. No current elements, singular panel integrals or matching mesh.
"""

from itertools import product

import numpy as np

from casimir_search.quadrature import rule

from .integrate import field_from_moments
from .rounded_family import radial_points, radius
from .runtime import CPU


def collocation(s, n, depth):
    if s.kind != "A" or not 0 < depth < 1 or n < 2 or n > 22:
        raise ValueError("Require one analytic closed surface")
    u = np.tan(np.pi / 4 * ((np.arange(n) + 0.5) * 2 / n - 1))
    v, w = np.meshgrid(u, u)
    directions = np.concatenate(
        [
            np.roll(
                np.column_stack([np.full(n * n, sign), v.ravel(), w.ravel()]),
                axis,
                axis=1,
            )
            for axis, sign in product(range(3), (-1, 1))
        ]
    )
    if s.modes or s.target != "cube":
        from .radial import position_normal

        xyz, normal = position_normal(directions, s)
    else:
        xyz = radial_points(directions, s.k, s.side)
        normal = (
            xyz - np.clip(xyz, -s.k, s.k)
            if radius(s.k, s.side) > 1e-12
            else np.sign(directions) * (abs(directions) == 1.0)
        )
        normal /= np.linalg.norm(normal, axis=1)[:, None]
    basis = np.eye(3)[np.argmin(abs(normal), axis=1)]
    a = np.cross(normal, basis)
    a /= np.linalg.norm(a, axis=1)[:, None]
    return xyz, np.stack([a, np.cross(normal, a)], axis=1), xyz * (1 + depth)


def traces(x, y, k, xp, *, curl=False):
    """Off-source K=(k²I−grad grad)G and (curl K)/k for Yukawa G."""
    d = x[:, None, :] - y[None, :, :]
    r = xp.linalg.norm(d, axis=2)
    u = d / r[..., None]
    g = xp.exp(-r * k) / (4 * np.pi * r**3)
    v = r * k
    if curl:
        a, b, c = u.transpose(2, 0, 1)
        z = xp.zeros_like(a)
        return (
            xp.stack([z, -c, b, c, z, -a, -b, a, z], axis=2).reshape(*r.shape, 3, 3)
            * (-v * (1 + v) * g)[..., None, None]
        )
    return (g * (v * v + v + 1))[..., None, None] * xp.eye(3) - (
        g * (v * v + 3 * v + 3)
    )[..., None, None] * u[:, :, :, None] * u[:, :, None, :]


def interior(
    s,
    points,
    n,
    order,
    cutoff,
    depth=0.35,
    *,
    dual=False,
    runtime=CPU,
    spectrum=None,
    envelope=None,
    boundary=None,
):
    xp = runtime.xp
    if boundary is None:
        boundary = collocation(s, n, depth)
    xyz, a, src = map(xp.asarray, boundary)
    p = xp.asarray(points)
    m = 2 * len(src)
    moments = xp.zeros((len(p), 2, 3, 3))
    with runtime.errors():
        for k, w in zip(*rule(order, 0, cutoff), strict=True):

            def left(y, curl, k=k):
                return a[:, None] @ traces(xyz, y, k, xp, curl=curl)

            matrix = (
                (left(src, dual) @ a.transpose(0, 2, 1)[None])
                .transpose(0, 2, 1, 3)
                .reshape(m, m)
            )
            rhs = (
                xp.stack([left(p, t) for t in (False, True)], axis=3)
                .transpose(0, 2, 1, 3, 4)
                .reshape(m, -1)
            )
            coeff = xp.linalg.solve(matrix, rhs).reshape(m, len(p), 2, 3)
            blocks = []
            for i in range(2):
                block = (
                    traces(p, src, k, xp, curl=bool(i) ^ dual)
                    @ a.transpose(0, 2, 1)[None]
                )
                # curl curl G = −K at off-source points.
                weight = -w if dual and i else w
                values = block.transpose(0, 2, 1, 3).reshape(len(p), 3, m) @ coeff[
                    :, :, i
                ].transpose(1, 0, 2)
                term = weight / (2 * np.pi) * (values + values.swapaxes(1, 2))
                moments[:, i] += term
                if spectrum is not None:
                    if i == 0:
                        spectrum.append([float(k), float(w)])
                    spectrum[-1].append(
                        runtime.host(xp.trace(term, axis1=1, axis2=2)) * (0.5 - i)
                    )
                if envelope is not None:
                    blocks.append(
                        weight * block.transpose(0, 2, 1, 3).reshape(len(p), 3, m)
                    )
                del block
            if envelope is not None:
                r = xp.stack(blocks, axis=1).reshape(-1, m) @ coeff.reshape(m, -1)
                envelope.add(k, w, r / (2 * np.pi))
                del blocks, r
            del matrix, rhs, coeff
    return field_from_moments(runtime.host(moments), m)
