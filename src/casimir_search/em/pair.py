"""Block Cholesky for groups of independently meshed PEC conductors."""

import numpy as np

from casimir_search.quadrature import rule

from .basis import assemble, rwg
from .green import VacuumKernel, probe_fields, yukawa
from .integrate import field_from_moments, integrate, upload
from .mesh import validate_scene
from .runtime import CPU
from .sampling import probe_sampling


def _coupling(first, second, k, runtime, correct):
    """Build M12 only. Recompute the cross distances to limit live GPU storage."""
    g = yukawa(runtime.distance(first.points, second.points), k, runtime.xp)

    if correct is not None:
        correct(g, k)

    def project(a, b):
        return a.T @ (b.T @ g.T).T

    block = project(first.divergence, second.divergence)
    for a, b in zip(first.components, second.components, strict=True):
        block += k**2 * project(a, b)
    return block


def _group(bodies, mesh, runtime, panels, degree):
    host = rwg(bodies)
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
    _check_separation(bodies, panels)
    return integrate_many(
        bodies,
        probes,
        order=order,
        cutoff=cutoff,
        batch=batch,
        runtime=runtime,
        panels=panels,
        probe_degree=probe_degree,
    )


def integrate_many(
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
    """Two algebraic groups, independent edge spaces and all orders of scattering.

    Partition whole bodies only. Near pairs across groups receive precisely
    the same disjoint-panel correction as in the direct, single-matrix solve.
    """
    bodies = tuple(bodies)
    probes = np.asarray(probes, dtype=np.float64)
    if len(bodies) < 2:
        return integrate(
            bodies,
            probes,
            order=order,
            cutoff=cutoff,
            batch=batch,
            runtime=runtime,
            panels=panels,
            probe_degree=probe_degree,
        )
    if not 1 <= order <= 512 or not 0 < cutoff < np.inf or not 1 <= batch <= 256:
        raise ValueError("Invalid block integration parameters")
    validate_scene(bodies, probes, max_faces=12544, max_probes=64000)
    groups = [[], []]
    loads = [0, 0]
    for body in sorted(bodies, key=lambda b: -len(b.triangles)):
        i = int(loads[0] > loads[1])
        groups[i].append(body)
        loads[i] += len(body.triangles)
    if max(loads) > 6272:
        raise ValueError("Reduce mesh size to at most 6272 faces per block")
    left, right = [np.concatenate([b.triangles for b in group]) for group in groups]
    correct = panels.cross(left, right, runtime.xp) if panels is not None else None
    a, source_a, kernel_a = _group(groups[0], left, runtime, panels, probe_degree)
    b, source_b, kernel_b = _group(groups[1], right, runtime, panels, probe_degree)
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
            cross = runtime.whiten(lower_a, _coupling(a, b, k, runtime, correct))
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
