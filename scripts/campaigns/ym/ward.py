"""Independent Haar integration by parts on terminal configurations and force diagnostics."""

import argparse
from pathlib import Path

import numpy as np
from pilot import schedules
from reduce import save

from casimir_search.ym.observations import FLOW, RECTANGLES, SMEAR
from casimir_search.ym.stress import HC, blocked, jackknife, matching, spacing, wilson


def dagger(x):
    return x.swapaxes(-1, -2).conj()


def conditional(links, L, beta, walls, strength):
    """Build 4D conditional link loads with NumPy rolls, without device code."""
    u = links.reshape((L,) * 4 + (4, 3, 3))
    mask = np.isin(np.indices((L,) * 4)[2], walls)
    for m in range(4):
        total = np.zeros_like(u[..., m, :, :])
        for j in range(4):
            if j == m:
                continue
            v = u[..., j, :, :]
            forward = v @ np.roll(u[..., m, :, :], -1, j) @ dagger(np.roll(v, -1, m))
            back = dagger(v) @ u[..., m, :, :] @ np.roll(v, -1, m)
            if strength and m != 2 and j != 2:
                w = np.where(mask, strength, 1.0)[..., None, None]
                forward *= w
                back *= w
            total += forward + np.roll(back, 1, j)
        a = u[..., m, :, :] @ dagger(total)
        h = (a - dagger(a)) / (2j)
        f = np.trace(a, axis1=-2, axis2=-1).real
        tr = np.trace(h, axis1=-2, axis2=-1).real
        dsq = 0.5 * ((abs(h) ** 2).sum(axis=(-2, -1)) - tr**2 / 3)
        active = ~mask if m != 2 and strength is None else np.ones_like(mask)
        yield (
            ((4 / 3) * f[active]).mean(),
            (beta / 3 * dsq[active]).mean(),
            int(active.sum()),
        )


def terminal(root):
    for mode in ("flux", "walls", "audit"):
        for cfg in schedules(mode):
            name, L, beta, _, _, _, _, _, walls, strength = cfg
            with np.load(root / (mode + "-01") / (name + ".npz")) as f:
                vals = list(conditional(f["links"], L, beta, walls, strength))
            lhs, rhs, n = np.array(vals).T
            actual = np.average(rhs, weights=n) / np.average(lhs, weights=n)
            yield {
                "name": name,
                "active": int(n.sum()),
                "lhs": np.average(lhs, weights=n),
                "rhs": np.average(rhs, weights=n),
                "ratio": actual,
            }


def force(data):
    for name in ("coarse", "hot", "wide", "fine", "operator", "operator_fine"):
        a = data[name + "_blocks"]
        beta = 6.0 if "fine" in name else 5.8
        L = 16 if name == "wide" or beta == 6 else 12
        h = spacing(beta)
        for smear, g in (
            zip(SMEAR, a.transpose(1, 0, 2, 3, 4, 5)) if a.ndim == 6 else [(5, a)]
        ):
            if smear == 0:
                continue  # avoid weak denominator in largest loop
            b = blocked(g, 2)
            for i, t in enumerate(FLOW):
                U, E = matching(beta, t)

                def estimator(x, i=i, U=U, E=E, L=L, h=h):
                    sample = x[..., i, :, -1, :]

                    def row(R, T):
                        return sample[..., RECTANGLES.index((R, T)), :]

                    def potential(R):
                        return -np.log(row(R, 6)[..., 0] / row(R, 4)[..., 0]) / 2

                    f = (potential(6) - potential(2)) / 4
                    p = -wilson(row(4, 6), U, E)[..., 1] * L**2
                    return np.stack((f, p, f - p), axis=-1) * (HC / h) ** 2

                x, e = jackknife(b, estimator)
                yield {
                    "name": name,
                    "stout": smear,
                    "t": t,
                    "force": x[0],
                    "force_se": e[0],
                    "tension": x[1],
                    "tension_se": e[1],
                    "difference": x[2],
                    "difference_se": e[2],
                }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("runs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    save(args.out / "identity.csv", terminal(args.runs))
    with np.load(args.archive / "moments.npz") as f:
        save(args.out / "force.csv", force(f))
