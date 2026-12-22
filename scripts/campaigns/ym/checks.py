"""Transverse compensation test and covariance-aware mirror shape comparison."""

import argparse
from pathlib import Path

import numpy as np
from reduce import save
from scipy.special import kv

from casimir_search.ym.observations import FLOW, RECTANGLES, SMEAR
from casimir_search.ym.stress import (
    HC,
    blocked,
    jackknife,
    matching,
    mean_error,
    spacing,
    wilson,
)


def shell(a, U, E, L, h):
    """Core includes center and four axial neighbours in the mid-plane."""
    values = wilson(a, U, E)[..., 4]
    core = values[..., 0] + 4 * values[..., 1]
    total = values[..., -1] * L**2
    return np.stack((core, total - core, total), axis=-1) * (HC / h) ** 2


def transverse(data):
    for name in ("coarse", "hot", "wide", "fine", "operator", "operator_fine"):
        a = data[name + "_blocks"]
        beta = 6.0 if "fine" in name else 5.8
        L = 16 if name == "wide" or beta == 6 else 12
        h = spacing(beta)
        for smear, group in (
            zip(SMEAR, a.transpose(1, 0, 2, 3, 4, 5)) if a.ndim == 6 else [(5, a)]
        ):
            for i, t in enumerate(FLOW):
                U, E = matching(beta, t)
                for j, (R, T) in enumerate(RECTANGLES):
                    b = blocked(group[:, i, j], 2)
                    w = b[:, 0, 0]
                    if w.mean() <= 5 * mean_error(w):
                        continue
                    x, e = jackknife(
                        b, lambda v, U=U, E=E, L=L, h=h: shell(v, U, E, L, h)
                    )
                    # Compare independently varied Lambda at fixed spacing.
                    shifted = [
                        wilson(b.mean(0)[0], *matching(beta, t, scale))[4] * HC / h**4
                        for scale in (0.554, 0.650)
                    ]
                    yield {
                        "name": name,
                        "stout": smear,
                        "R": R,
                        "T": T,
                        "t": t,
                        "core": x[0],
                        "core_se": e[0],
                        "outer": x[1],
                        "outer_se": e[1],
                        "total": x[2],
                        "total_se": e[2],
                        "mid_lambda_low": shifted[0],
                        "mid_lambda_high": shifted[1],
                    }


def massive(r, m):
    """Eq. 7 in lattice units with amplitude one. m is in inverse lattice units."""
    if m == 0:
        return -(np.pi**2) / (45 * r**3)
    n = np.arange(1, 513)[:, None]
    return -2 * m**2 / np.pi**2 / r * np.sum(kv(2, 2 * n * m * r) / n**2, axis=0)


def mirrors(data):
    a = spacing(5.8)
    for group in (16, 32, 64):
        samples = np.array([blocked(data[f"w{k}_obs"][:, 1], group) for k in range(7)])
        means = samples.mean(1)
        var = samples.var(1, ddof=1) / samples.shape[1]
        for lo in (2, 3):
            r = np.arange(lo, 7, dtype=float)
            cov = np.diag(var[lo:]) + 4 * var[1] + var[0]
            y = means[lo:] - 2 * means[1] + means[0]
            precision = np.linalg.inv(cov)
            for m in np.arange(0, 101) / 100:
                ma = m * a / HC
                curve = (
                    massive(r, ma)
                    + massive(12 - r, ma)
                    - 2 * massive(np.array([12.0]), ma)
                )
                for offset in (False, True):
                    A = (
                        np.stack([curve, np.ones_like(curve)], axis=-1)
                        if offset
                        else curve[:, None]
                    )
                    coeff = np.linalg.solve(A.T @ precision @ A, A.T @ precision @ y)
                    res = y - A @ coeff
                    yield {
                        "block": group,
                        "minimum": lo,
                        "offset": int(offset),
                        "mass_GeV": m,
                        "C0": coeff[0],
                        "baseline": coeff[1] if offset else 0.0,
                        "chi2": res @ precision @ res,
                        "dof_fixed": len(r) - len(coeff),
                    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    with np.load(args.archive / "moments.npz") as f:
        data = {key: f[key] for key in f.files}
    save(args.out / "transverse.csv", transverse(data))
    save(args.out / "mass.csv", mirrors(data))
