"""Block Cholesky for two independently meshed PEC sheets."""

import numpy as np

from casimir_search.quadrature import rule

from .basis import assemble, rwg
from .green import VacuumKernel, probe_fields, yukawa
from .integrate import field_from_moments, upload
from .mesh import validate_scene
from .runtime import CPU
from .sampling import probe_sampling


def _coupling(first, second, k, runtime):
    """Build M12 only. Recompute the cross distances to limit live GPU storage."""
    g = yukawa(runtime.distance(first.points, second.points), k, runtime.xp)

    def project(a, b):
        return a.T @ (b.T @ g.T).T

    block = project(first.divergence, second.divergence)
    for a, b in zip(first.components, second.components, strict=True):
        block += k**2 * project(a, b)
    return block


def _sheet(body, runtime, panels, degree):
    mesh = body.triangles
    host = rwg([body])
    sampled = probe_sampling(host, mesh, degree)
    currents = upload(host, runtime)
    sources = currents if sampled is host else upload(sampled, runtime)
    kernel = VacuumKernel(
        mesh, host.points, xp=runtime.xp, distance=runtime.distance, panels=panels
    )
    return currents, sources, kernel


def _check_separation(bodies, panels):
    # The self kernels handle near panels on each sheet. Require a conservative
    # lower bound on cross distances before using the regular product there.
    if panels is None or not panels.near:
        return
    a, b = [body.triangles for body in bodies]
    gap = np.maximum(a.min((0, 1)) - b.max((0, 1)), b.min((0, 1)) - a.max((0, 1)))
    diameters = [
        np.linalg.norm(t - np.roll(t, 1, axis=1), axis=-1).max() for t in (a, b)
    ]
    if np.linalg.norm(np.maximum(gap, 0)) <= panels.near * np.mean(diameters):
        raise ValueError("Cross-gap near pairs require the direct integrator")


def integrate_pair(
    bodies,
    probes,
    *,
    order=32,
    cutoff=32.0,
    batch=128,
    runtime=CPU,
    panels=None,
    probe_degree=2,
):
    """Solve two independent edge systems and their exact Schur complement."""
    bodies = tuple(bodies)
    probes = np.asarray(probes, dtype=np.float64)
    if len(bodies) != 2 or any(len(b.triangles) > 6272 for b in bodies):
        raise ValueError("Expected two bodies with up to 6272 faces each")
    if (
        not 1 <= order <= 512
        or not np.isfinite(cutoff)
        or cutoff <= 0
        or not 1 <= batch <= 256
    ):
        raise ValueError("Invalid pair integration parameters")
    validate_scene(bodies, probes, max_faces=12544, max_probes=64000)
    _check_separation(bodies, panels)
    a, source_a, kernel_a = _sheet(bodies[0], runtime, panels, probe_degree)
    b, source_b, kernel_b = _sheet(bodies[1], runtime, panels, probe_degree)
    na, nb = (c.divergence.shape[1] for c in (a, b))
    xp = runtime.xp
    points = xp.asarray(probes)
    accum = xp.zeros((len(points), 2, 3, 3), dtype=xp.float64)

    def rhs(p, source, n, k):
        return (
            probe_fields(p, source, k, xp=xp, distance=runtime.distance)
            .reshape(-1, n)
            .T
        )

    freq, weights = rule(order, 0, cutoff)
    with runtime.errors():
        for k, w in zip(freq, weights / np.pi):
            lower_a = runtime.factor(assemble(kernel_a.evaluate(k), a, k))
            schur = assemble(kernel_b.evaluate(k), b, k)
            cross = runtime.whiten(lower_a, _coupling(a, b, k, runtime))
            schur -= cross.T @ cross
            lower_b = runtime.factor(schur)
            del schur
            for start in range(0, len(points), batch):
                sl = slice(start, start + batch)
                y = runtime.whiten(lower_a, rhs(points[sl], source_a, na, k))
                z = runtime.whiten(
                    lower_b, rhs(points[sl], source_b, nb, k) - cross.T @ y
                )
                for values in (y, z):
                    block = values.T.reshape(-1, 2, 3, len(values))
                    accum[sl] += w * (block @ block.swapaxes(-1, -2))
                del y, z, values, block
            del lower_a, lower_b, cross
    return field_from_moments(runtime.host(accum), na + nb)
