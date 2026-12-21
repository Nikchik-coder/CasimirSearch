"""Constrained charts for outward splines on two finite square PEC sheets."""

import numpy as np
from scipy.optimize import brentq

from .design import BASIS, Spline, _bezier_extraction, area_rule, spline_pair

# The latent genes are independent per chart. There are fewer than 50 free
# directions after imposing contact. Pack only the active coordinates.
DIMENSIONS = {"pocket": 9, "corner": 24, "center": 42, "channel": 38, "ledge": 29}


def _envelope(h):
    # At indices 2 and 4 the extracted controls are adjacent averages.
    # Enforce nonnegative averages on the middle row and column, then on
    # their four intersections. Index 3 is an average of indices 2 and 4.
    for grid in (h, h.T):
        for j in (0, 1, 3, 4):
            grid[2, j] = max(grid[2, j], -min(grid[1, j], grid[3, j]))
    h[2, 2] = max(
        h[2, 2], max(-h[i, 2] - h[2, j] - h[i, j] for i in (1, 3) for j in (1, 3))
    )
    e = _bezier_extraction()
    return h * (0.3 / max(0.3, (e @ h @ e.T).max()))


def _free(x, indices, *, signed=False):
    h = np.zeros((5, 5))
    for value, (i, j) in zip(x, indices, strict=True):
        # Squared coordinates resolve tiny features near zero. The central
        # coefficient can reach 1.2 as max B2(u)B2(v) = 1/4.
        h[i, j] = (1.2 if i == j == 2 else 0.3) * value**2
    if signed:
        # Keep the independent knot controls, but allow a negative interior
        # coefficient down to the local Bernstein bound, e.g. a ring of dips.
        for grid in (h, h.T):
            for j in (0, 1, 3, 4):
                limit = min(grid[1, j], grid[3, j])
                grid[2, j] -= limit * (1 - grid[2, j] / 0.3)
    return _envelope(h)


def _center(x):
    h = np.zeros((5, 5))
    boundary = [(i, j) for i, j in np.ndindex(5, 5) if i in (0, 4) or j in (0, 4)]
    for v, ij in zip(x[:16], boundary, strict=True):
        h[ij] = 0.3 * v * v
    a, b, c, d, t = 0.1 * x[16:] ** 2
    h[1:4, 1:4] = [
        [a + c + t, -a - t, a + d + t],
        [-c - t, t, -d - t],
        [b + c + t, -b - t, b + d + t],
    ]
    return _envelope(h)


def _span(lower, upper):
    """Make the upper line or terrace reach the lower witness in world units."""
    width = spline_pair([lower, np.zeros_like(lower)])[0].width

    def excess(scale):
        return area_rule(Spline(upper * scale))(width) - 9

    if excess(1) > 0:
        upper = upper * (brentq(excess, 0, 1) if excess(0) < 0 else 0)
    return upper


def decode(chart, genes):
    """Map a unit hypercube to two certified coefficient nets."""
    x = np.asarray(genes, dtype=float)
    if x.shape != (DIMENSIONS[chart],) or not np.all((0 <= x) & (x <= 1)):
        raise ValueError("Invalid unit coordinates")
    upper = np.zeros((5, 5))
    if chart == "center":
        return np.stack([_center(x[:21]), _center(x[21:])])
    if chart == "pocket":
        lower = _free(x, [(i + 1, j + 1) for i, j in np.ndindex(3, 3)])
    elif chart == "channel":
        # The lower rim touches at v=.5. The upper sheet touches along v=.5.
        lower = _free(
            x[:23], [(i, j) for i, j in np.ndindex(5, 5) if i or j not in (1, 2)]
        )
        lower[0, 1] = lower[0, 3]
        lower[0, 2] = -lower[0, 3]
        a, b, c = 0.3 * x[23:].reshape(3, 5) ** 2
        upper = _span(lower, np.column_stack([a, b, -b, b, c]))
    else:
        lower = _free(x[:24], list(np.ndindex(5, 5))[1:], signed=chart == "ledge")
        if chart == "ledge":
            # Support only on the far half of the upper sheet.
            upper[4] = 0.3 * x[24:] ** 2
            upper = _span(lower, upper)
    return np.stack([lower, upper])


def certificate(chart, nets):
    """Reconstruct smooth sheets and prove both equalities by point witnesses."""
    sheets = spline_pair(nets)
    lo, hi = sheets
    if chart == "center":
        witness = (0.0, 0.0)
    elif chart == "channel":
        witness = (-lo.width / 2, 0.0)
    elif chart in ("ledge", "pocket", "corner"):
        witness = (-lo.width / 2, -lo.width / 2)
    else:
        raise ValueError("Unknown chart")
    proof = {}
    for key, sheet in zip(("lower", "upper"), sheets, strict=True):
        w = sheet.width
        p = sheet.profile
        uv = 0.5 + np.array(witness) / w
        if w > 3 + 1e-12 or min(uv) < -1e-11 or max(uv) > 1 + 1e-11:
            raise ValueError("Gap witness outside sheet")
        a, b = BASIS(np.clip(uv, 0, 1))
        if abs(a @ p.heights @ b) > 1e-11:
            raise ValueError("Missing common gap witness")
        proof[key + "_width"] = w
        proof[key + "_area"] = area_rule(p, 64)(w)
        if abs(proof[key + "_area"] - 9) > 1e-10:
            raise ValueError("Smooth area mismatch")
    if abs(hi.profile.evaluate([0.5])[0, 0]) > 1e-12:
        raise ValueError("Missing target clearance witness")
    return sheets, dict(
        **proof, gap_x=witness[0], gap_y=witness[1], gap=1.0, clearance=0.35
    )


def holdout(seed=410032):
    """Previously unseen, non-mirrored shapes, with two independently curved sheets."""
    rng = np.random.default_rng(seed)
    for i in range(32):
        chart = ("channel", "ledge", "center")[i % 3]
        x = rng.random(DIMENSIONS[chart]) * (0.13 + 0.79 * (i / 31) ** 1.35)
        yield chart, decode(chart, x)
