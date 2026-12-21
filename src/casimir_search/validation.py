"""Height controls, refinement grids and stress diagnostics without file I/O."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar

from .field3d import (
    aligned,
    axis,
    cylinder,
    geometry,
    objective,
    regular,
    sphere_exact,
    sphere_test,
    stress,
    whole_ray,
)


def solo_average(bodies, points, weights, **opts):
    return sum(
        weights @ stress((c[None], A[None]), points, **opts) for c, A in zip(*bodies)
    )


def refine_height(u, v, gpu=False, paired=False, observe=None):
    layout = aligned if paired else regular
    p, w = cylinder(2, 12 if paired else 9, 5)

    def score(h):
        value = objective(
            layout(h, u, v),
            quad=(p, w),
            n=56,
            nf=22,
            eta=0.65 if paired else 0.56,
            gpu=gpu,
        )

        if observe is not None:
            observe(h, value)
        return value

    opt = minimize_scalar(
        score, method="bounded", bounds=(0.85, 1.3), options={"xatol": 0.0005}
    )
    if not opt.success:
        raise RuntimeError(opt.message)
    return opt.x


# n, eta, rotation index, frequency nodes, cutoff, nr, nphi, nz, core ray nodes
GRIDS = [
    (32, 0.60, 0, 18, 16, 1, 6, 3, 28),
    (64, 0.60, 0, 24, 16, 2, 9, 5, 40),
    (96, 0.55, 2, 30, 20, 2, 12, 6, 56),
    (144, 0.60, 0, 34, 22, 3, 12, 7, 72),
    (176, 0.52, 1, 38, 24, 3, 14, 7, 84),
]
HEAD = [
    "design",
    "n",
    "eta",
    "rotation",
    "nf",
    "limit",
    "nr",
    "na",
    "nz",
    "nray",
    "sphere_relative_error",
    "volume_minimal",
    "volume_conformal",
    "solo_sum_minimal",
    "solo_sum_conformal",
    "axis_integral_minimal",
    "axis_integral_conformal",
    "center_minimal",
    "center_conformal",
]


@dataclass(frozen=True)
class Validation:
    row: list
    axis_profile: np.ndarray | None
    volume_profile: np.ndarray | None


def validate(label, d, spec, gpu=False, profile=False):
    n, eta, rot, nf, limit, nr, na, nz, nray = spec
    opts = {"n": n, "eta": eta, "rot": rot, "nf": nf, "limit": limit, "gpu": gpu}
    err = sphere_test(**opts) / sphere_exact() - 1
    p, w = cylinder(nr, na, nz)
    q, v = whole_ray(nray)
    z = np.linspace(-4.0, 4.0, 401) if profile else np.array([0.0])
    pts = np.vstack([p, q, axis(z)])
    bodies = geometry(d)
    vals = stress(bodies, pts, **opts, improved=True)
    target = vals[: len(p)]
    ray = vals[len(p) : len(p) + len(q)]
    line = vals[-len(z) :]
    solo = solo_average(bodies, p, w, **opts, improved=True)
    row = [label, *spec, err, *(w @ target), *solo, *(v @ ray), *line[len(z) // 2]]
    return Validation(
        row,
        np.column_stack([z, line]) if profile else None,
        np.column_stack([p, w, target]) if profile else None,
    )
