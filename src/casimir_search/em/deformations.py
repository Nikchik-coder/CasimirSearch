"""Fixed two-sheet controls, including exact wave and flat-center profiles."""

from dataclasses import dataclass

import numpy as np

from .design import Spline, equal_area


@dataclass(frozen=True)
class Wave:
    rise: float
    cycles: int
    breaks = (0.0, 0.25, 0.5, 0.75, 1.0)

    def evaluate(self, axis):
        h = self.rise * np.sin(self.cycles * np.pi * (axis - 0.5)) ** 2
        return np.broadcast_to(h[:, None], (len(axis), len(axis)))

    def gradient(self, axis):
        k = self.cycles * np.pi
        return self.rise * k * np.sin(2 * k * (axis[:, None] - 0.5)), np.zeros_like(
            axis
        )


@dataclass(frozen=True)
class Rim:
    rise: float
    breaks = (0.0, 0.25, 0.75, 1.0)

    def evaluate(self, axis):
        h = self.rise / 2 * np.maximum(abs(4 * axis - 2) - 1, 0) ** 3
        return h[:, None] + h[None, :]

    def gradient(self, axis):
        g = (
            6
            * self.rise
            * np.sign(axis - 0.5)
            * np.maximum(abs(4 * axis - 2) - 1, 0) ** 2
        )
        return g[:, None], g[None, :]


def family(name, rise):
    """Graph signs describe outward displacement from the two gap planes."""
    if not 0 <= rise <= 0.3:
        raise ValueError("Rise must lie between 0 and .3")
    flat = Spline(np.zeros((5, 5)))
    # Exact coefficients of (u-1/2)^2 for the two cubic spans.
    q = np.array([3, 1, -1, 1, 3]) / 12
    radial = 2 * (q[:, None] + q[None, :])
    cap = np.zeros((5, 5))
    cap[2, 2] = 4
    outward = Spline(rise * radial)
    if name == "convex":
        return outward, flat
    if name == "concave":
        return Spline(rise * (1 - radial)), flat
    if name == "saddle":
        return Spline(rise * (0.5 + 2 * (q[:, None] - q[None, :]))), flat
    if name == "bump":
        return Spline(rise * (1 - cap)), flat
    if name == "dent":
        return Spline(rise * cap), flat
    if name == "paraboloids":
        return outward, outward
    if name == "mixed":
        # A localized central protrusion facing a shallower paraboloid.
        return Spline(rise * (1 - cap)), Spline(0.5 * rise * radial)
    if name == "crossed":
        # Differently curved, orthogonal cylinders with common closest point.
        return Spline(4 * rise * np.tile(q[:, None], (1, 5))), Spline(
            2 * rise * np.tile(q, (5, 1))
        )
    if name == "offset":
        # Asymmetric even within the plane, with maxima on different rims.
        corners = np.zeros((5, 5))
        corners[0, :] = rise * np.array([1, 0.6, 0.3, 0.2, 0])
        return Spline(corners), Spline(0.7 * corners.T[::-1])
    if name == "rim":
        return Rim(rise), Rim(rise)
    if name == "wave1":
        return Wave(rise, 1), flat
    if name == "wave2":
        return Wave(rise, 2), flat
    raise ValueError("Unknown deformation")


def designs():
    cases = {"flat": equal_area(*family("paraboloids", 0))}
    for name in (
        "paraboloids",
        "convex",
        "concave",
        "saddle",
        "bump",
        "dent",
        "mixed",
        "crossed",
        "offset",
        "rim",
        "wave1",
        "wave2",
    ):
        for rise in (0.03, 0.12, 0.30):
            cases[f"{name}-{round(100 * rise):02d}"] = equal_area(*family(name, rise))
    return cases
