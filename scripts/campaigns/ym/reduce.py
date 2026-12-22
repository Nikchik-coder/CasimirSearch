"""Reduce blocked moments independent of the simulator. No device or compiler needed."""

import argparse
import csv
from pathlib import Path

import numpy as np

from casimir_search.ym.observations import FLOW, RECTANGLES, SMEAR
from casimir_search.ym.stress import (
    FIELDS,
    GEV,
    HC,
    blocked,
    jackknife,
    matching,
    mean_error,
    spacing,
    wall,
    wilson,
)


def save(path, rows):
    rows = list(rows)
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def estimates(x, e, factor):
    return {
        f + suffix: float(v) * factor
        for suffix, vals in (("", x), ("_se", e))
        for f, v in zip(FIELDS, vals)
    }


def chains(data):
    for key in data.files:
        if not key.endswith("_obs"):
            continue
        name = key[:-4]
        a = data[key]
        for group in (1, 4, 8, 16, 32, 64):
            if len(a) % group or len(a) // group < 4:
                continue
            groups = blocked(a, group)
            yield {
                "name": name,
                "n": len(a),
                "group": group,
                "plaquette": a[:, 0].mean(),
                "plaquette_se": mean_error(groups)[0],
                "raw": a[:, 1].mean(),
                "raw_se": mean_error(groups)[1],
                "early": a[: len(a) // 2, 0].mean(),
                "late": a[len(a) // 2 :, 0].mean(),
            }


def loops(data):
    for name in ("coarse", "hot", "wide", "fine", "operator", "operator_fine"):
        a = data[name + "_blocks"]
        beta = 6.0 if "fine" in name else 5.8
        L = 16 if name == "wide" or beta == 6 else 12
        h = spacing(beta)
        for smear, group in (
            zip(SMEAR, a.transpose(1, 0, 2, 3, 4, 5)) if a.ndim == 6 else [(5, a)]
        ):
            tags = (
                ["center"]
                + ["r" + str(i) for i in range(1, group.shape[3] // 2)]
                + ["z" + str(i) for i in range(1, group.shape[3] // 2)]
                + ["plane"]
            )
            for i, t in enumerate(FLOW):
                U, E = matching(beta, t)
                for j, (R, T) in enumerate(RECTANGLES):
                    b = group[:, i, j]
                    w = b[:, 0, 0]
                    np.testing.assert_allclose(
                        b[:, :, 0],
                        np.broadcast_to(w[:, None], b[:, :, 0].shape),
                        atol=2e-14,
                    )
                    for size in (1, 2, 4):
                        blocks = blocked(b, size)
                        err = mean_error(blocks[:, 0, 0])
                        resolved = w.mean() > 5 * err
                        x, e = jackknife(blocks, lambda a, U=U, E=E: wilson(a, U, E))
                        for k, tag in enumerate(tags):
                            if size != 2 and tag not in ("center", "plane"):
                                continue
                            axial = int(tag[-1]) if tag.startswith("z") else 0
                            radial = int(tag[-1]) if tag.startswith("r") else 0
                            distance = min(np.hypot(abs(R / 2 - axial), radial), T / 2)
                            line = tag == "plane"
                            factor = (HC / h) ** 2 * L**2 if line else HC / h**4
                            si = GEV / (HC * 1e-15) if line else GEV / 1e-45
                            yield dict(
                                name=name,
                                stout=smear,
                                beta=beta,
                                L=L,
                                a_fm=h,
                                R=R,
                                T=T,
                                R_fm=h * R,
                                T_fm=h * T,
                                t=t,
                                tag=tag,
                                block=size * 16,
                                n=len(w) * 16,
                                W=w.mean(),
                                W_se=err,
                                denominator=int(resolved),
                                alpha_U=U,
                                alpha_E=E,
                                clear=int(distance > np.sqrt(8 * t)),
                                units="GeV2" if line else "GeV/fm3",
                                **estimates(x[k], e[k], factor),
                                Nz_SI=x[k, 4] * factor * si,
                                Nz_se_SI=e[k, 4] * factor * si,
                                rho_SI=x[k, 0] * factor * si,
                            )


def audits(data):
    for name, beta in [("operator", 5.8), ("operator_fine", 6.0)]:
        b = blocked(data[name + "_blocks"], 2)
        for i, t in enumerate(FLOW):
            U, E = matching(beta, t)
            for j, (R, T) in enumerate(RECTANGLES):
                if R == T:
                    x = b[:, 0, i, j, 0]
                    np.testing.assert_allclose(x[:, 1], x[:, 2], rtol=0, atol=2e-14)

                def difference(v, U=U, E=E):
                    r = wilson(v, U, E)[..., 4]
                    return r[..., 2] - r[..., 1]

                x, e = jackknife(b[:, :, i, j, 0], difference)
                yield {
                    "name": name,
                    "R": R,
                    "T": T,
                    "t": t,
                    "delta_Nz_10_2": x * HC / spacing(beta) ** 4,
                    "se": e * HC / spacing(beta) ** 4,
                }


def mirror_chains(data):
    for group in (16, 32, 64):
        for i in range(10):
            single = 7 if i >= 7 else 1
            r = (0, 0, 2, 3, 4, 5, 6, 0, 2, 4)[i]
            ref = {i: 1, single: -2, 0: 1} if r else {i: 1, 0: -1} if i else {0: 1}
            a = [v * blocked(data[f"w{k}_obs"][:, 1], group) for k, v in ref.items()]
            val = sum(x.mean() for x in a)
            err = np.sqrt(sum(mean_error(x) ** 2 for x in a))
            yield {
                "name": "w" + str(i),
                "sector": "interaction" if r else "single" if i else "vacuum",
                "multiplier": "8" if i >= 7 else "frozen" if i else "1",
                "D": r,
                "D_fm": r * spacing(5.8),
                "block": group,
                "raw": data[f"w{i}_obs"][:, 1].mean(),
                "a3": val,
                "a3_se": err,
                "GeV_fm2": val * HC / spacing(5.8) ** 3,
                "J_m2": val * HC / spacing(5.8) ** 3 * GEV / 1e-30,
            }


def profiles(data):
    for j, t in enumerate(FLOW):
        U, E = matching(5.8, t)
        full = [wall(blocked(data[f"w{i}_blocks"][:, j], 2), U, E) for i in range(10)]
        for i, r in enumerate((0, 0, 2, 3, 4, 5, 6, 0, 2, 4)):
            if not i:
                continue
            for tag in ("subtracted", "interaction") if r else ("single",):
                if tag == "interaction":
                    one = full[7 if i >= 7 else 1]
                    parts = [full[i], full[0], -one - np.roll(one, r, axis=1)]
                else:
                    parts = [full[i], -full[0]]
                parts = [(a + a[:, (r - np.arange(12)) % 12]) / 2 for a in parts]
                x = sum(a.mean(0) for a in parts)
                err = np.sqrt(sum(mean_error(a) ** 2 for a in parts))
                for z in range(12):
                    yield dict(
                        name="w" + str(i),
                        D=r,
                        t=t,
                        sector=tag,
                        z=z,
                        **estimates(x[z], err[z], HC / spacing(5.8) ** 4),
                    )


def reduce(source, out):
    out.mkdir(exist_ok=True, parents=True)
    with np.load(source / "moments.npz") as f:
        data = {k: f[k] for k in f.files}
        save(out / "statistics.csv", chains(f))
    save(out / "mirrors.csv", mirror_chains(data))
    save(out / "boundaries.csv", profiles(data))
    save(out / "operator.csv", audits(data))
    save(out / "flux.csv", loops(data))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", nargs="?", type=Path)
    args = parser.parse_args()
    reduce(args.source, args.out or args.source)
