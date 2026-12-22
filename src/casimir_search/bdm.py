"""Linear edge fluxes for a second discretization of the finite PEC problem."""

import numpy as np
from scipy.sparse import csr_matrix

from .em.basis import Currents


def linear_flux(bodies):
    """Two endpoint traces per internal edge, zero outward current at open rims.

    A triangle with edge (j,k) opposite i has local function
    lambda_j (v_j-v_i)/(2A) for the trace at j. Its divergence is 1/(2A).
    The signed sum of the two functions gives the original RWG function.
    Use common endpoint labels across faces, regardless of vertex ordering.
    """
    bary = np.eye(3) / 2 + 1 / 6
    edges = 0
    points = []
    rows = []
    cols = []
    values = []
    blocks = []
    for body in bodies:
        mesh = body.triangles
        first = len(points)
        begin = edges
        incidence = {}
        for t, vertices in enumerate(mesh):
            points.extend(bary @ vertices)
            for i in range(3):
                ends = sorted((tuple(vertices[j]), j) for j in range(3) if j != i)
                key = tuple(pos for pos, j in ends)
                incidence.setdefault(key, []).append((t, i, ends))
        for sides in incidence.values():
            if len(sides) > 2:
                raise ValueError("Non-manifold edge")
            if len(sides) < 2:
                continue
            for sign, (t, i, ends) in zip((1.0, -1.0), sides, strict=True):
                for label, (_, j) in enumerate(ends):
                    delta = mesh[t, j] - mesh[t, i]
                    rows.extend(first + 3 * t + q for q in range(3))
                    cols.extend([edges + label] * 3)
                    values.extend(
                        (sign / 6)
                        * np.column_stack([bary[:, j, None] * delta, np.ones(3)])
                    )
            edges += 2
        if begin == edges:
            raise ValueError("Empty current space")
        blocks.append((slice(first, len(points)), slice(begin, edges)))
    matrices = [
        csr_matrix((v, (rows, cols)), shape=(len(points), edges))
        for v in np.asarray(values).T
    ]
    return Currents(np.asarray(points), tuple(matrices[:3]), matrices[3], tuple(blocks))


def direct_linear_flux(
    bodies, points, *, order, cutoff, runtime, panels, batch=96, split=False
):
    """Assemble a single coupled system with no pair decomposition."""
    from .em.basis import assemble
    from .em.green import VacuumKernel, probe_fields
    from .em.integrate import upload
    from .em.mesh import validate_scene
    from .em.observables import stress_tensor
    from .em.sampling import probe_sampling
    from .quadrature import rule

    points = np.asarray(points, dtype=np.float64)
    validate_scene(bodies, points, max_faces=4096, max_probes=8000)
    if not 1 <= batch <= 128 or not 1 <= order <= 128 or not 0 < cutoff <= 64:
        raise ValueError("Invalid integration rule")
    xp = runtime.xp
    mesh = np.concatenate([b.triangles for b in bodies])
    host = linear_flux(bodies)
    basis = upload(host, runtime)
    sources = upload(probe_sampling(host, mesh, 5), runtime)
    kernel = VacuumKernel(
        mesh, host.points, xp=xp, distance=runtime.distance, panels=panels
    )
    probes = xp.asarray(points)
    accum = xp.zeros((len(points), 3, 3), dtype=xp.float64)
    parts = xp.zeros((2, len(points))) if split else None
    with runtime.errors():
        for k, w in zip(*rule(order, 0, cutoff), strict=True):
            factor = runtime.factor(assemble(kernel.evaluate(k), basis, k))
            for start in range(0, len(points), batch):
                sl = slice(start, start + batch)
                f = probe_fields(
                    probes[sl], sources, k, xp=xp, distance=runtime.distance
                )
                # Independent electric and magnetic contractions.
                for source, sign in zip(xp.split(f, 2, axis=1), (1, -1), strict=True):
                    y = runtime.whiten(factor, source.reshape(-1, len(factor)).T)
                    y = y.T.reshape(-1, 3, len(factor))
                    accum[sl] += sign * (w / np.pi) * (y @ y.swapaxes(1, 2))
                    if split:
                        parts[int(sign < 0), sl] += (
                            sign * (w / (2 * np.pi)) * xp.sum(y * y, axis=(1, 2))
                        )
                    del y
                del f, source
            del factor
    runtime.sync()
    tensor = stress_tensor(runtime.host(accum))
    if split:
        from .em.integrate import Field

        return Field(tensor, *runtime.host(parts), basis.divergence.shape[1])
    return tensor
