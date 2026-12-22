"""Reconstruct the two interior PEC traces directly from RWG sheet currents."""

import numpy as np

from casimir_search.quadrature import rule

from .basis import assemble, rwg
from .green import VacuumKernel, probe_fields
from .hadamard import Boundary
from .integrate import upload
from .panels import PanelRule
from .runtime import CPU
from .sampling import probe_sampling


def facets(bodies):
    tri = np.concatenate([b.triangles for b in bodies])
    a, b, c = tri.transpose(1, 0, 2)
    cross = np.cross(b - a, c - a)
    area = 0.5 * np.linalg.norm(cross, axis=1)
    return Boundary(tri.mean(1), cross / (2 * area[:, None]), area)


def current_rule(bodies, target, weights, order, cutoff, runtime=CPU):
    """Yield M = k² X_free and weighted edge loads j/k on an enclosing surface."""
    mesh = np.concatenate([b.triangles for b in bodies])
    if len(mesh) > 4096 or not np.isclose(weights.sum(), 1.0) or np.any(weights < 0):
        raise ValueError("Check face count and target weights")
    xp = runtime.xp
    host = rwg(bodies)
    if host.divergence.shape[1] * 2 != 3 * len(mesh):
        raise ValueError("Requires welded PEC surfaces")
    field = upload(probe_sampling(host, mesh, 5), runtime)
    kernel = VacuumKernel(
        mesh,
        host.points,
        xp=xp,
        distance=runtime.distance,
        panels=PanelRule(6, near=1.5),
    )
    currents = upload(host, runtime)
    p = xp.asarray(target)
    scale = xp.asarray(np.sqrt(weights))
    with runtime.errors():
        for k, w in zip(*rule(order, 0, cutoff), strict=True):
            L = runtime.factor(assemble(kernel.evaluate(k), currents, k))
            rows = []
            for start in range(0, len(p), 96):
                s = slice(start, start + 96)
                f = probe_fields(p[s], field, k, xp=xp, distance=runtime.distance)
                rows.append((f * scale[s, None, None]).reshape(-1, len(L)))
                del f
            y = runtime.whiten(L, xp.concatenate(rows).T)
            del rows
            z = xp.linalg.solve(L.T, y)
            yield k, w / (2 * np.pi), currents, L, y, z
            del L, y, z


def surface_gradient(bodies, target, weights, order, cutoff, runtime=CPU):
    """Quadrature mean of squared current and charge on each triangle."""
    ev = facets(bodies)
    xp = runtime.xp
    area = xp.asarray(ev.area)
    g = xp.zeros((len(area), 2))
    sign = xp.array([-1.0, 1.0])
    spec = []
    for k, w, c, _, y, z in current_rule(
        bodies, target, weights, order, cutoff, runtime
    ):
        spec.append(-w * sign * (y * y).reshape(len(y), -1, 2, 3).sum(axis=(0, 1, 3)))
        values = (c.divergence @ z) ** 2
        for a in c.components:
            values += k * k * (a @ z) ** 2
        # The basis includes area/3 on each of three degree-two samples.
        g += (
            sign
            * w
            * 3
            * values.reshape(len(area), -1, 2, 3).sum(axis=(1, 3))
            / area[:, None] ** 2
        )
        del z, y, values
    spec = runtime.host(xp.stack(spec))
    return spec.sum(0), runtime.host(g), spec


def torus(major, minor, n):
    """Circumscribe a ring torus by certified planar triangles."""
    from .mesh import Surface
    from .shell import topology

    if n < 4 or minor <= 0 or major <= minor:
        raise ValueError("Require a regular ring")
    theta, phi = np.meshgrid(
        np.pi * np.arange(2 * n) / n, np.pi * np.arange(4 * n) / (2 * n)
    )
    radial = np.stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)], axis=-1)
    normal = radial * np.cos(theta[..., None])
    normal[..., 2] = np.sin(theta)
    for step in range(1, 81):
        size = minor + step * 0.0005
        if size >= major:
            break
        a = major * radial + size * normal
        b = np.roll(a, 1, axis=0)
        c, d = np.roll(b, 1, axis=1), np.roll(a, 1, axis=1)
        mesh = np.stack([a, b, c, a, c, d], axis=2).reshape(-1, 3, 3)
        p = mesh.mean(1)
        r = np.linalg.norm(p[:, :2], axis=1)
        u = p[:, :2] / r[:, None]
        v = np.column_stack([r - major, p[:, 2]])
        v /= np.linalg.norm(v, axis=1)[:, None]
        # Bound rho below by a projection and above by barycentric radii.
        low = np.einsum("ni,nji->nj", u, mesh[:, :, :2])
        high = np.linalg.norm(mesh[:, :, :2], axis=2)
        rho = np.where(v[:, :1] > 0, low, high)
        bound = v[:, :1] * (rho - major) + v[:, 1:] * mesh[:, :, 2]
        if bound.min() >= minor + 1e-10:
            if topology(mesh) != (1, 0, 0):
                raise ValueError("Nonconforming torus")
            return Surface(mesh)
    raise ValueError("Insufficient clearance")
