"""Cluster CPU controls with independent refinements of spatial and field rules."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from casimir_search.em.accessible import measure, stress_scores, survival
from casimir_search.em.interiors import cube_octant, cube_tensor, spherical, unit_rule

H = (0.5, 0.35, 0.25, 0.2, 0.15, 0.1, 0.05, 0.025, 0.01, 0.005)
V = 0.027
B = np.cbrt(3 * V / (4 * np.pi))
THRESHOLDS = [0, 0.1, 1, 10, 100, 1000, 10000]


def hollow(h, q):
    c = 0.75
    d = np.cbrt(c**3 + 3 * V / (4 * np.pi))
    R = d + h
    rows = []
    for f in [1, 0.99, 0.9, 0.75, 0.5, 0.25, 0.1, 0.01]:
        a = (c - h) * f
        area = 4 * np.pi * (a * a + R * R)
        if area > 18:
            continue
        r = np.array([c, d])
        z = spherical(R, r, q, a)
        means = 4 * np.pi / V * np.diff(z[:, 1, :] * r**3, axis=-1).ravel()
        U = means[:3].sum()
        rows.append(
            {
                "f": f,
                "a": a,
                "R": R,
                "area": area,
                "U": U,
                "outer": means[0],
                "slope": means[-1],
                "reverse": means[3:5].sum(),
            }
        )
    if 4 * np.pi * R**2 <= 18:
        if rows:
            outer = rows[-1]["outer"]
        else:
            r = np.array([c, d])
            outer = 4 * np.pi / V * np.diff(spherical(R, r, q)[0, 1] * r**3)[0]
        rows.append(
            {
                "f": 0,
                "a": 0,
                "R": R,
                "area": 4 * np.pi * R**2,
                "U": outer,
                "outer": outer,
                "slope": 0,
                "reverse": outer,
            }
        )
    return rows


def assess(task):
    folder, kind, h, q = task
    label = f"{kind}-{h}-{q}"
    base = {"kind": kind, "h": h, "q": q}
    if kind == "layer":
        return [dict(**base, **r) for r in hollow(h, q)]
    fixed = kind.endswith("fixed")
    ball = kind.startswith("ball")
    if ball or kind == "circum":
        radius = 0.5 if fixed else (B if ball else 0.15 * np.sqrt(3)) + h
        edge = radius - h
        area = 4 * np.pi * radius**2
        n = (28, 52)[q]
        x, w = unit_rule(n)
        # Cluster near the wall. Avoid evaluating exactly at the origin.
        r = edge * (1 - (1 - x) ** 2)
        wt = w * 2 * edge * (1 - x) * 4 * np.pi * r * r
        probes = np.r_[r, edge]
        z = spherical(radius, probes, q)[0]
        if ball:
            rho, pr, pt = z[:, :-1]
            pressure_mean = 3 * z[1, -1]
            ray = 2 * edge * (w @ (2 * (1 - x) * (rho + pr)))
            # Orientation rule for a fixed laboratory z direction.
            mu, b = unit_rule(40)
            p = (pt[:, None] + (pr - pt)[:, None] * mu**2).ravel()
            weights = np.outer(wt, b).ravel()
            nec = measure(np.repeat(rho, len(mu)) + p, weights)
            local = measure(rho + np.minimum(pr, pt), wt)
            record = measure(rho, wt)
            record.update(
                pressure_mean=pressure_mean,
                ray=ray,
                wall_rho=z[0, -1],
                radial=z[1, -1],
                tangential=z[2, -1],
                pressure0=pressure_mean / 3,
                pressure1=pressure_mean / 3,
                pressure2=pressure_mean / 3,
            )
            for name, m in [("best_local", local), ("z", nec)]:
                record.update(
                    {name + "_" + k: m[k] for k in ("mean", "negative", "occupied")}
                )
            extra = {"r": r, "pr": pr, "pt": pt}
        else:
            # Positive octant, integrate radius with smooth clamped interpolation at zero.
            p, wt = cube_octant(0.30, (20, 36)[q])
            norm = np.linalg.norm(p, axis=1)
            tab = np.r_[-probes[::-1], probes]
            rho, pr, pt = CubicSpline(tab, np.c_[z[:, ::-1], z], axis=1)(norm)
            u = p / norm[:, None]
            t = np.zeros((len(p), 4, 4))
            t[:, 0, 0] = rho
            t[:, 1:, 1:] = (
                np.eye(3) * pt[:, None, None]
                + (pr - pt)[:, None, None] * u[:, :, None] * u[:, None, :]
            )
            record = stress_scores(t, wt, octant=True)
            ray_r = 0.15 * x
            v = CubicSpline(tab, np.c_[z[:, ::-1], z], axis=1)(ray_r)
            record["ray"] = 0.3 * (w @ (v[0] + v[1]))
            extra = {"r": norm, "pr": pr, "pt": pt}
    else:
        side = 1 if fixed else 0.3 + 2 * h
        region = side - 2 * h
        if region <= 0:
            return []
        area = 6 * side**2
        n = (20, 38)[q]
        x, w = unit_rule(n)
        p, wt = cube_octant(region, n)
        t = cube_tensor(x * region / 2, side, (88, 144)[q])
        rho = t[:, 0, 0]
        record = stress_scores(t, wt, octant=True)
        ray = cube_tensor(np.r_[0, x * region / 2], side, (88, 144)[q]).reshape(
            (n + 1,) * 3 + (4, 4)
        )[0, 0, 1:]
        record["ray"] = region * (w @ (ray[:, 0, 0] + ray[:, 3, 3]))
        extra = {"x": x * region / 2}
    if area > 18:
        raise ValueError(label)
    record.update(
        {f"V{a}": b for a, b in zip(THRESHOLDS, survival(rho, wt, THRESHOLDS))}
    )
    record.update(area=area, scaled=h**4 * record["mean"])
    if q:
        np.savez_compressed(folder / (label + ".npz"), rho=rho, vol=wt, **extra)
    print(label, record["mean"], flush=True)
    return [dict(**base, **record)]


def main(folder):
    tasks = [
        (folder, k, h, q)
        for k, h, q in product(
            ["cube", "ball", "circum", "layer", "cube-fixed", "ball-fixed"], H, [0, 1]
        )
        if not (k.endswith("fixed") and h >= 0.5)
    ]
    with ProcessPoolExecutor(8) as pool:
        rows = [r for group in pool.map(assess, tasks) for r in group]
    for name in ["layer", "volume"]:
        data = [r for r in rows if (name == "layer") == (r["kind"] == "layer")]
        with (folder / (name + ".csv")).open("w") as stream:
            out = csv.DictWriter(
                stream,
                fieldnames=list(dict.fromkeys(k for row in data for k in row)),
                lineterminator="\n",
            )
            out.writeheader()
            out.writerows(data)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
