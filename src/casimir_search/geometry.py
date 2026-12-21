"""Equal-volume spheroids arranged around an unobstructed central ray."""

from dataclasses import dataclass
from itertools import combinations
from math import cos, dist, hypot, isfinite, radians, sin


@dataclass(frozen=True)
class Spheroid:
    center: tuple[float, float, float]
    axis: tuple[float, float, float]
    polar_radius: float
    equatorial_radius: float


def staggered_triples(
    *,
    sphere_radius: float,
    tube_radius: float,
    layer_separation: float,
    twist_deg: float,
    aspect_ratio: float,
    tilt_deg: float,
) -> list[Spheroid]:
    """Build two triples tangent to the same cylinder about the z axis.

    Positive tilt tips the outward-pointing polar axis toward increasing
    cylindrical radius. Twist rotates the upper triple about z.
    """
    lengths = (sphere_radius, tube_radius, layer_separation, aspect_ratio)
    for x in (*lengths, twist_deg, tilt_deg):
        if isinstance(x, bool) or not isfinite(x):
            raise ValueError("Geometry parameters must be finite numbers")
    if min(lengths) <= 0:
        raise ValueError("Radii, layer separation and aspect ratio must be positive")

    # a * b**2 = sphere_radius**3 and a / b = aspect_ratio.
    b = sphere_radius / aspect_ratio ** (1 / 3)
    a = b * aspect_ratio
    tilt = radians(tilt_deg)
    # The polar axis lies in the radial-z plane, so the closest point
    # to the ray lies in that plane too. Use the projected half-width.
    ring_radius = tube_radius + hypot(a * sin(tilt), b * cos(tilt))
    if not isfinite(ring_radius) or min(a, b) <= 0:
        raise ValueError("Geometry exceeds floating-point range")
    bodies = []
    for sign, offset in [(-1, 0), (1, twist_deg)]:
        for i in range(3):
            phi = radians(offset + 120 * i)
            x, y = cos(phi), sin(phi)
            center = (ring_radius * x, ring_radius * y, sign * layer_separation / 2)
            axis = (sin(tilt) * x, sin(tilt) * y, sign * cos(tilt))
            bodies.append(Spheroid(center, axis, a, b))

    # Disjoint enclosing spheres suffice to certify separation for this seed.
    # This conservative check can reject valid, tightly packed spheroids.
    for first, second in combinations(bodies, 2):
        if dist(first.center, second.center) <= 2 * max(a, b):
            raise ValueError("Bounding spheres touch or overlap")
    return bodies
