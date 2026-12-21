"""Equal smooth area for two height graphs with independent projected widths."""

from dataclasses import dataclass
from typing import Protocol

import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import brentq

from casimir_search.quadrature import rule

from .mesh import grid_axis, triangulate

BASIS = BSpline([0] * 4 + [0.5] + [1] * 4, np.eye(5), 3)


class Profile(Protocol):
    """Outward displacement in [0,.3] over the unit parameter square."""

    breaks: tuple[float, ...]

    def evaluate(self, axis): ...
    def gradient(self, axis): ...


def _bezier_extraction():
    # Endpoint values and one-sided tangent controls of each cubic span.
    left, middle, right = BASIS([0, 0.5, 1])
    a, b, c = BASIS([0, 0.5, 1], nu=1) / 6
    return np.array([left, left + a, middle - b, middle, middle + b, right - c, right])


@dataclass(frozen=True)
class Spline:
    heights: np.ndarray
    breaks = (0.0, 0.5, 1.0)

    def __post_init__(self):
        h = np.array(self.heights, dtype=float, copy=True)
        if h.shape != (5, 5) or not np.isfinite(h).all():
            raise ValueError("Expected 25 finite outward height coefficients per sheet")
        transform = _bezier_extraction()
        hull = transform @ h @ transform.T
        if hull.min() < -1e-13 or hull.max() > 0.3 + 1e-13:
            raise ValueError("Cannot certify both height bounds on each Bezier patch")
        h.setflags(write=False)
        object.__setattr__(self, "heights", h)

    def evaluate(self, axis):
        b = BASIS(axis)
        return b @ self.heights @ b.T

    def gradient(self, axis):
        b, d = BASIS(axis), BASIS(axis, nu=1)
        return d @ self.heights @ b.T, b @ self.heights @ d.T


def area_rule(profile, order=24):
    nodes, weights = [
        np.concatenate(parts)
        for parts in zip(
            *(rule(order, a, b) for a, b in zip(profile.breaks, profile.breaks[1:]))
        )
    ]
    dx, dy = profile.gradient(nodes)
    slopes = dx**2 + dy**2
    return lambda width: float(width * (weights @ np.sqrt(width**2 + slopes) @ weights))


@dataclass(frozen=True)
class Sheet:
    profile: Profile
    width: float
    sign: int

    def mesh(self, cells, grading):
        u = grid_axis(cells, grading)
        x, y = np.meshgrid(
            self.width * (u - 0.5), self.width * (u - 0.5), indexing="ij"
        )
        z = self.sign * (0.5 + self.profile.evaluate(u))
        return triangulate(np.stack((x, y, z), axis=-1))


def equal_area(lower, upper):
    """Keep 9 area units per sheet. Verify the area with a higher order rule."""
    pair = []
    for sign, profile in zip((-1, 1), (lower, upper)):
        area = area_rule(profile)
        w = (
            3.0
            if abs(area(3.0) - 9) < 1e-13
            else brentq(lambda x, area=area: area(x) - 9, 1.0, 3.0)
        )
        if abs(area_rule(profile, 48)(w) - 9) > 1e-10:
            raise ValueError("Area quadrature did not converge")
        pair.append(Sheet(profile, w, sign))
    return tuple(pair)


def spline_pair(heights):
    """50 independently supplied coefficients, subject to the height envelope."""
    h = np.asarray(heights, dtype=float)
    if h.shape != (2, 5, 5):
        raise ValueError("Expected two independent 5 by 5 grids")
    return equal_area(Spline(h[0]), Spline(h[1]))


def verify_contact(bodies):
    """Require witnesses for equality of gap and clearance in the comparison set."""
    heights = []
    flat = []
    for sign, body in zip((-1, 1), bodies, strict=True):
        x, y, z = body.triangles.reshape(-1, 3).T
        z = z * sign
        if (
            z.min() < 0.5 - 1e-12
            or z.max() > 0.8 + 1e-12
            or max(abs(x).max(), abs(y).max()) > 1.5 + 1e-12
        ):
            raise ValueError("Invalid sheet envelope")
        hits = abs(z - 0.5) < 1e-12
        if not hits.any():
            raise ValueError("Missing .5 height witness")
        heights.append(bool((hits & (abs(x) < 1e-12) & (abs(y) < 1e-12)).any()))
        flat.append(bool(hits.all()))
    # Both touch the two midplane offsets at the origin, or one is flat
    # and spans the whole other's projection. A flat control spans width 3.
    if not all(heights) and not any(
        flag
        and np.ptp(body.triangles[:, :, 0]) >= 3 - 1e-12
        and np.ptp(body.triangles[:, :, 1]) >= 3 - 1e-12
        for flag, body in zip(flat, bodies)
    ):
        raise ValueError("No common witness for unit gap and .35 clearance")
