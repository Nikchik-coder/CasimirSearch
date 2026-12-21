"""Plane mode integrals, analytic limits and independent checks of the BEM."""

import numpy as np

from casimir_search.quadrature import rule

from .integrate import integrate
from .mesh import square
from .observables import infinite_plates
from .refinement import sphere
from .solver import solve


def plane_modes(z, gap=None):
    """Integrate reflected and round-trip terms of Sopova & Ford, Eqs. 52–57."""
    if z <= 0 or (gap is not None and z >= gap):
        raise ValueError("Probe must be in the vacuum half-space or gap")
    nearest = z if gap is None else min(z, gap - z)
    k, w = rule(128, 0.0, 32 / nearest)
    factor = w * k**3 / (4 * np.pi**2)
    image = np.exp(-2 * k * z)
    if gap is None:
        return float(factor @ image), float(-factor @ image)
    reflected = (image + np.exp(-2 * k * (gap - z))) / (-np.expm1(-2 * k * gap))
    standing = -2 / 3 * np.exp(-2 * k * gap) / (-np.expm1(-2 * k * gap))
    return float(factor @ (standing + reflected)), float(
        factor @ (standing - reflected)
    )


def references():
    """Each row compares a measured quantity to a benchmark with absolute tolerance."""
    p = np.array([[0.03, 0.04, 0.05], [-0.1, 0.12, 0.08]])
    empty = integrate([], p)
    yield "empty", float(abs(empty.tensor).max()), 0.0, 0.0
    for z in (0.25, 0.5, 0.75):
        e, b = plane_modes(z)
        yield f"half_space_electric_{z}", e, 3 / (32 * np.pi**2 * z**4), 1e-12
        yield f"half_space_magnetic_{z}", b, -3 / (32 * np.pi**2 * z**4), 1e-12
        yield f"half_space_total_{z}", e + b, 0.0, 1e-14
        yield (
            f"gap_total_{z}",
            sum(plane_modes(z, 1.0)),
            infinite_plates(1.0)[0, 0],
            1e-12,
        )
    scene = [square(3, z, 5) for z in (-0.5, 0.5)]
    first = integrate(scene, p, order=24, cutoff=32)
    full = solve(scene, p, order=24, cutoff=32)
    yield (
        "full_tensor_agreement",
        float(abs(first.tensor - full.tensor).max()),
        0.0,
        1e-11,
    )
    for scale in (0.5, 2.0):
        second = integrate(
            [square(3 * scale, z * scale, 5) for z in (-0.5, 0.5)],
            p * scale,
            order=24,
            cutoff=32 / scale,
        )
        yield (
            f"rescale_{scale}",
            float(abs(first.density - second.density * scale**4).max()),
            0.0,
            1e-11,
        )
    for count in (250, 500):
        probes = np.vstack([np.eye(3) * r for r in (1.5, 2.0, 3.0)])
        exterior = integrate([sphere(count)], probes, order=32, cutoff=32.0)
        for i, u in enumerate(exterior.density):
            yield f"exterior_density_{count}_{i}", float(u), 0.0, 0.0
