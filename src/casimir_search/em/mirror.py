"""Parity reduction for two disjoint surfaces reflected across the z=0 plane."""

import numpy as np

from casimir_search.quadrature import rule

from .basis import assemble, rwg
from .green import VacuumKernel, probe_fields, yukawa
from .integrate import field_from_moments, upload
from .mesh import validate_scene
from .runtime import CPU
from .sampling import probe_sampling

SIGNS = (1, 1, -1)


def verify_reflection(bodies, panels):
    if len(bodies) != 2:
        raise ValueError("Expected two bodies")
    a, b = (s.triangles for s in bodies)
    if a[:, :, 2].max() >= 0 or not np.array_equal(a * SIGNS, b):
        raise ValueError("Require corresponding triangles reflected through z=0")
    # Cross blocks use the regular product rule only. A conservative separation
    # test excludes scenes needing a disjoint near-pair correction there.
    if panels is not None and panels.near:
        diameter = np.linalg.norm(np.roll(a, 1, axis=1) - a, axis=-1).max()
        if -2 * a[:, :, 2].max() <= diameter * panels.near:
            raise ValueError("Near pairs across the gap require the full solver")


def integrate_mirror(
    bodies,
    probes,
    *,
    order=32,
    cutoff=32.0,
    batch=128,
    runtime=CPU,
    panels=None,
    probe_degree=2,
    composite_level=0,
):
    """Use (M11 ± M12) and (F1 ± F2)/sqrt(2) for a reflected PEC pair."""
    bodies = tuple(bodies)
    probes = np.asarray(probes, dtype=float)
    if (
        composite_level
        or not 1 <= order <= 512
        or not np.isfinite(cutoff)
        or cutoff <= 0
        or not 1 <= batch <= 256
    ):
        raise ValueError("Invalid mirror solver configuration")
    verify_reflection(bodies, panels)
    validate_scene(bodies, probes, max_faces=12544, max_probes=64000)
    mesh = bodies[0].triangles
    host = rwg(bodies[:1])
    sampled = probe_sampling(host, mesh, probe_degree)
    currents = upload(host, runtime)
    sources = currents if sampled is host else upload(sampled, runtime)
    n = currents.divergence.shape[1]
    xp = runtime.xp
    reflect = xp.asarray(SIGNS)
    points = xp.asarray(probes)
    accum = xp.zeros((len(points), 2, 3, 3), dtype=xp.float64)
    kernel = VacuumKernel(
        mesh, host.points, xp=xp, distance=runtime.distance, panels=panels
    )
    other = runtime.distance(currents.points, currents.points * reflect)
    # E transforms as a polar vector, B as an axial vector.
    signs = xp.concatenate([reflect, -reflect])[:, None]
    freq, weights = rule(order, 0, cutoff)
    with runtime.errors():
        for k, w in zip(freq, weights / (2 * np.pi)):
            diagonal = assemble(kernel.evaluate(k), currents, k)
            coupling = assemble(yukawa(other, k, xp), currents, k, signs=SIGNS)
            even = runtime.factor(diagonal + coupling)
            odd = runtime.factor(diagonal - coupling)
            del diagonal, coupling
            for start in range(0, len(points), batch):
                sl = slice(start, start + batch)
                f = probe_fields(
                    points[sl], sources, k, xp=xp, distance=runtime.distance
                )
                h = probe_fields(
                    points[sl] * reflect, sources, k, xp=xp, distance=runtime.distance
                )
                h *= signs
                for sign, lower in ((1, even), (-1, odd)):
                    rhs = (f + sign * h).reshape(-1, n).T
                    y = runtime.whiten(lower, rhs).T.reshape(-1, 2, 3, n)
                    accum[sl] += w * (y @ y.swapaxes(-1, -2))
                    del y, rhs
                del f, h, lower
            del even, odd
    return field_from_moments(runtime.host(accum), 2 * n)
