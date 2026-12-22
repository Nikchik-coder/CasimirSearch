"""Oriented line integrals of lowest-order Yee edge fields on x=x(y) planes."""

import numpy as np
from scipy.sparse import block_diag, coo_matrix, eye


def tangent_rows(axes, period, lo, hi, reverse=False):
    """Project two sets of yz links and their joining x links onto one plane.

    The plane crosses exactly one x cell. Each slanted link follows the
    diagonal path in the xy cell. The interpolated field is linear in its
    transverse coordinate, so its path integral is exact by midpoint sampling.
    """
    if hi[0] != lo[0] + 1 or min(np.subtract(hi, lo)) <= 0:
        raise ValueError("Need one cell across x and a nonempty yz face")
    widths = [np.diff(np.r_[x, x[0] + period]) for x in axes]
    dual = [0.5 * (d + np.roll(d, 1)) for d in widths]
    a, b, c = lo
    ny, nz = hi[1] - b, hi[2] - c
    y = axes[1][b : b + ny + 1]
    t = (y - y[0]) / (y[-1] - y[0])
    if reverse:
        t = 1 - t
    # Block order yz at lower x, yz at upper x, then the x links.
    dy = ny * (nz + 1)
    n = dy + (ny + 1) * nz
    values = []

    def add(row, col, component, coords, w):
        scale = widths[component][coords[component]]
        for k in range(3):
            if k != component:
                scale /= dual[k][coords[k]]
        values.append((row, col, w * np.sqrt(scale)))

    for i in range(ny + 1):
        for j in range(nz + 1):
            k = i * (nz + 1) + j
            if i < ny:
                mid = 0.5 * (t[i] + t[i + 1])
                for side, w in enumerate((1 - mid, mid)):
                    add(k, k + side * n, 1, (a + side, b + i, c + j), w)
                    add(
                        k,
                        2 * n + k + side * (nz + 1),
                        0,
                        (a, b + i + side, c + j),
                        0.5 * (t[i + 1] - t[i]),
                    )
            if j < nz:
                row = dy + i * nz + j
                for side, w in enumerate((1 - t[i], t[i])):
                    add(row, row + side * n, 2, (a + side, b + i, c + j), w)
    rows, cols, data = zip(*values, strict=True)
    return coo_matrix(
        (data, (rows, cols)), shape=(n, 2 * n + (ny + 1) * (nz + 1))
    ).tocsr()


def tilt_operator(axes, period, blocks, reverse):
    """Replace the last two auxiliary rectangles by the actual sloping trace."""
    from .yee import Block

    lower, _, upper, _ = blocks[-4:]
    low = tuple(s.start for s in lower.indices)
    high = tuple(s.stop - 1 for s in blocks[-1].indices)
    high = (high[0], high[1], high[2] + 1)
    if (
        upper.component != 1
        or lower.component != 1
        or lower.indices[1:] != upper.indices[1:]
    ):
        raise ValueError("Expected matching parallel yz supports")
    transform = tangent_rows(axes, period, low, high, reverse)
    x = Block(
        0,
        (
            slice(low[0], high[0]),
            *(slice(a, b + 1) for a, b in zip(low[1:], high[1:], strict=True)),
        ),
    )
    count = sum(b.size for b in blocks[:-4])
    return [*blocks, x], block_diag([eye(count), transform], format="csr")
