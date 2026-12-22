"""One physical cube. Normalize by clearance only inside the Maxwell solver."""

import numpy as np

from .radial import surface_area, unit
from .rounded_family import area
from .shell import Shell
from .sources import collocation


def shape(h, kind):
    if not 0.005 <= h <= 0.5:
        raise ValueError("Outside clearance sweep")
    scale = 0.35 / h
    b = 0.30 * scale
    t = b / 2
    params = {
        "circum": (0, ()),
        "round": (t / 2, ()),
        "offset": (t, ()),
        "square": (t + 0.175, ()),
        "face": (t, ("zones", 0.03, 0.0, 0.0)),
        "edge": (t, ("zones", 0.0, 0.03, 0.0)),
        "corner": (t, ("zones", 0.0, 0.0, 0.03)),
        "wave": (t, ("wave", 0.018, 5.0)),
        "oval": (0, ()),
    }
    k, modes = params[kind]
    s = Shell(k, b, modes=modes)
    A = surface_area(s, 24) if modes else area(k, b)
    if kind == "oval":
        axes = oval_axes(t)
        A = 4 * np.pi * axes.max() ** 2
    if A > 18 * scale**2:
        raise ValueError("Area budget")
    return s, scale, A / scale**2


def oval_axes(t):
    # ||D^-1(x+y)|| <= t ||diag(D^-1)||_2 + .35/min(D).
    ratios = np.array([1.25, 1.0, 1.0])
    return ratios * (t * np.linalg.norm(1 / ratios) + 0.35)


def boundary(s, kind, n, depth):
    xyz, a, src = collocation(s, n, depth)
    if kind == "oval":
        axes = oval_axes(s.side / 2)
        xyz = unit(xyz) * axes
        normal = unit(xyz / axes**2)
        e = unit(np.cross(normal, np.eye(3)[np.argmin(abs(normal), axis=1)]))
        a = np.stack([e, np.cross(normal, e)], axis=1)
        src = xyz * (1 + depth)
    return xyz, a, src
