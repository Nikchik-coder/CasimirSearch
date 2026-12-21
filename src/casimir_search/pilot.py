"""Six-ellipsoid controls and starting populations for the original search."""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar

from .ellipsoids import ALT, HIGH, LOW, PI, aligned, regular
from .optimization import Bounds, Search


@dataclass(frozen=True)
class SixBodyFamily:
    paired: bool

    @property
    def bounds(self):
        lo, hi = np.tile(LOW, (6, 1)), np.tile(HIGH, (6, 1))
        if self.paired:
            lo[::2, 0] = 0.60
            hi[1::2, 0] = -0.60
            hi[::2, 1] += PI / 3
        return Bounds(lo, hi)

    @property
    def layout(self):
        return aligned if self.paired else regular

    def initialize(self, search: Search, start=None, prescan=True):
        if start is not None:
            self.bounds.check(start)
            search.submit(start, "warm-start")
        if prescan:
            controls = paired_controls if self.paired else sector_controls
            controls(search.submit)
        if search.best is None:
            search.submit(self.layout(1.06, -0.25, 0.18), "warm-start")

    def population(self, current, *, size, seed):
        if size < 8:
            raise ValueError("Population must be at least 8")
        rng = np.random.default_rng(seed)
        bounds = self.bounds
        lo, hi = bounds.low, bounds.high
        designs = [current.copy(), self.layout(1.06, -0.25, 0.18), self.layout(1.07)]
        for j in range(3, size):
            d = current + rng.normal(size=current.shape) * [
                0.10,
                0.028,
                0.045,
                0.04,
                0.27,
            ]
            if j % 5 == 0 and not self.paired:
                d[:, 0] *= rng.choice([-1.0, 1.0], 6)
            if j % 7 == 0:
                d = rng.uniform(lo, hi, size=current.shape)
            designs.append(np.clip(d, lo, hi))
        return np.array(designs)


def paired_controls(submit):
    for u, v in [(0.0, 0.0), (-0.25, 0.18)]:
        opt = minimize_scalar(
            lambda h, u=u, v=v: submit(aligned(h, u, v), "paired-height"),
            bounds=(0.61, 2.1),
            method="bounded",
            options={"xatol": 0.001},
        )
        for a in np.linspace(0, PI / 3, 13):
            d = regular(opt.x, u, v)
            d[::2, 1] = PI / 3 - a
            submit(d, "relative-angle")


def sector_controls(submit):
    def height(u, v, signs, stage):
        opt = minimize_scalar(
            lambda h: submit(regular(h, u, v, signs=signs), stage),
            bounds=(0.5, 2.1),
            method="bounded",
            options={"xatol": 0.001},
        )
        return opt.x

    submit(regular(0.0), "equator")
    height(0.0, 0.0, ALT, "sphere-height")
    height(0.0, 0.0, np.ones(6), "one-ring")
    h = height(-0.25, 0.18, ALT, "shape-height")
    for mask in range(64):
        signs = 1 - 2 * ((mask >> np.arange(6)) & 1)
        submit(regular(h, -0.25, 0.18, signs=signs), "assignment")
    for u in (-0.25, 0.0, 0.25):
        for v in (0.0, 0.09, 0.18):
            for tilt in [0.0] if v == 0 else [0.0, PI / 4, PI / 2]:
                submit(regular(h, u, v, tilt), "shape-grid")
