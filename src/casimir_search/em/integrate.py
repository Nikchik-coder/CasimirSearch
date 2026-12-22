"""Batched scattered electromagnetic fields without force or interaction solves."""

from dataclasses import dataclass

import numpy as np

from casimir_search.quadrature import rule

from .basis import Currents, assemble, rwg
from .green import VacuumKernel, probe_fields
from .mesh import validate_scene
from .observables import stress_tensor
from .runtime import CPU
from .sampling import composite_sampling, probe_sampling


@dataclass(frozen=True)
class Field:
    tensor: np.ndarray
    electric: np.ndarray
    magnetic: np.ndarray
    edges: int

    @property
    def density(self):
        return self.tensor[:, 0, 0]


def integrate(
    bodies,
    probes,
    *,
    order=32,
    cutoff=32.0,
    batch=256,
    runtime=CPU,
    panels=None,
    probe_degree=2,
    composite_level=0,
    envelope=None,
):
    """Return full static T and separate signed electric/magnetic energy densities."""
    probes = np.asarray(probes, dtype=np.float64)
    bodies = tuple(bodies)
    if (
        not 1 <= order <= 512
        or not np.isfinite(cutoff)
        or cutoff <= 0
        or not 1 <= batch <= 1024
    ):
        raise ValueError("Invalid quadrature or batch size")
    if not bodies:
        if (
            probes.ndim != 2
            or probes.shape[1] != 3
            or not 1 <= len(probes) <= 64000
            or not np.isfinite(probes).all()
        ):
            raise ValueError("Expected finite 3D probes")
        return Field(
            np.zeros((len(probes), 4, 4)),
            np.zeros(len(probes)),
            np.zeros(len(probes)),
            0,
        )
    # Match the 46x46 isolated control to its coupled Phase 5 mesh.
    limit = 4232 if len(bodies) == 1 else 4096
    validate_scene(bodies, probes, max_faces=limit, max_probes=64000)
    xp = runtime.xp
    host = rwg(bodies)
    mesh = np.concatenate([b.triangles for b in bodies])
    if composite_level and panels is not None:
        raise ValueError("Choose either composite or pair integration")
    probes_host = probe_sampling(host, mesh, probe_degree)
    if composite_level:
        host, mesh = composite_sampling(host, mesh, composite_level)
    kernel = VacuumKernel(
        mesh, host.points, xp=xp, distance=runtime.distance, panels=panels
    )

    currents = upload(host, runtime)
    sources = currents if probes_host is host else upload(probes_host, runtime)
    n = currents.divergence.shape[1]
    points = xp.asarray(probes)
    accum = xp.zeros((len(points), 2, 3, 3), dtype=xp.float64)
    freq, weights = rule(order, 0, cutoff)
    with runtime.errors():
        for k, w in zip(freq, weights / np.pi):
            m = assemble(kernel.evaluate(k), currents, k)
            lower = runtime.factor(m)
            del m
            blocks = []
            for start in range(0, len(points), batch):
                sl = slice(start, start + batch)
                fields = probe_fields(
                    points[sl], sources, k, xp=xp, distance=runtime.distance
                )
                # F M^-1 F^T = (L^-1 F^T)^T (L^-1 F^T). One triangular solve.
                y = runtime.whiten(lower, fields.reshape(-1, n).T).T.reshape(
                    -1, 2, 3, n
                )
                accum[sl] += w * (y @ y.swapaxes(-1, -2))
                if envelope is not None:
                    blocks.append(y.reshape(-1, n))
                del fields, y
            if envelope is not None:
                rows = xp.concatenate(blocks)
                envelope.add(k, w * np.pi, (w / 2) * (rows @ rows.T))
                del rows, blocks
            del lower
    return field_from_moments(runtime.host(accum), n)


def upload(values, runtime):
    xp = runtime.xp
    return Currents(
        xp.asarray(values.points),
        tuple(map(runtime.sparse, values.components)),
        runtime.sparse(values.divergence),
        values.blocks,
    )


def field_from_moments(accum, n):
    electric, magnetic = accum.transpose(1, 0, 2, 3)
    tensor = stress_tensor(electric - magnetic)
    return Field(
        tensor,
        np.trace(electric, axis1=1, axis2=2) / 2,
        -np.trace(magnetic, axis1=1, axis2=2) / 2,
        n,
    )
