"""Deterministic Phase 5 controls and mutable, variable-length body inventories."""

import json
from pathlib import Path

import numpy as np

from casimir_search.em.layouts import COUNTS, Layout
from casimir_search.strategies import fold

CAMPAIGNS = {"A": ("mean", 510041), "B": ("min_mean_null", 510088)}
SIZES = {
    "dish": 4,
    "walls": 7,
    "triangle": 3,
    "box": 3,
    "cube": 1,
    "shell": 3,
    "stack": 2,
    "frame": 3,
}


def decode(family, count, x):
    if family in ("dish", "walls"):
        d, w, q, f = x[:4]
        length, a, b = x[4:] if family == "walls" else (0.5, 0, 0)
        params = (
            0.115 * d,
            0.42 + 0.75 * w,
            4 * q,
            f,
            0,
            1 + 2 * length,
            0.5 + 0.94 * a * a,
            0.5 + 0.94 * b * b,
        )
    elif family == "triangle":
        params = (0.565 + 0.38 * x[0], 0.10 + 0.16 * x[1], x[2] * np.pi / 3)
    elif family in ("cube", "box"):
        params = tuple(0.1 + 0.36 * u for u in x)
        if family == "cube":
            params = params * 3
    elif family == "shell":
        params = (0.65 + 0.35 * x[0], 0.5 + 0.2 * x[1], 2 * np.pi * x[2] / count)
    else:
        params = (
            0.12 + 0.32 * x[0],
            0.25 + 0.75 * x[2] if family == "frame" else 0.0,
            0.4 * x[1],
        )
    return Layout(family, count, tuple(map(float, params)))


def controls():
    path = (
        Path(__file__).resolve().parents[3]
        / "results/electromagnetic/evolve-01/coefficients.json"
    )
    best = next(
        r for r in json.loads(path.read_text())["refined"] if r["index"] == 14020
    )
    net = np.asarray(best["nets"])[0]

    def spline(a, b):
        return Layout("spline", 2, (), np.stack([a * net, b * net]).tolist())

    out = {"flat": spline(0, 0), "p4": spline(1, 0), "mirror": spline(0, 1)}
    for pct in (25, 50, 75):
        out[f"spline-{pct}"] = spline(1 - pct / 100, pct / 100)

    def dish(d=0.034, w=0.95, c=0.145, f=0, offset=0):
        return Layout("dish", 2, (d, w, c * w * w / (2 * d), f, offset, 2.0, 0.5, 0.5))

    out["reference"] = dish()
    for d in (0.02, 0.05, 0.08):
        out[f"depth-{d}"] = dish(d=d)
    for w in (0.6, 0.8, 1.15):
        out[f"width-{w}"] = dish(w=w)
    for c in (0.04, 0.22, 0.28):
        out[f"curvature-{c}"] = dish(c=c)
    for pct in (0, 25, 50, 75, 100):
        if pct:
            out[f"split-{pct}"] = dish(f=pct / 100)
        # The far target corner is outside the disk, so clearance is exactly .35.
        out[f"offset-{pct}"] = dish(w=0.8, f=pct / 100, offset=0.48)
    return out


def initial(rng):
    # Cover every allowed family/count pair, then add close-wall controls
    # and additional competitors to the two-sheet incumbent.
    for family, counts in COUNTS.items():
        for n in counts:
            yield family, n, rng.random(SIZES[family]), None
    for n in (3, 4):
        for d in (0.0, 0.30):
            yield "walls", n, np.array([d, 0.65, 0.5, 0.0, 0.8, 0.0, 0.0]), None
    for i in range(3):
        yield "dish", 2, np.array([0.3, 0.65, 0.5, i * 0.25]), None


def mutate(item, rng, change):
    family, n = item["family"], item["count"]
    x = np.array(item["genes"])
    if change:
        # Attach/detach walls, layers, shell sectors or box faces.
        chain = next(
            group
            for group in (
                (("dish", 2), ("walls", 3), ("walls", 4)),
                (("box", 4), ("box", 5), ("cube", 6)),
                tuple((family, m) for m in COUNTS[family]),
            )
            if (family, n) in group
        )
        i = chain.index((family, n))
        choices = [j for j in (i - 1, i + 1) if 0 <= j < len(chain)]
        if choices:
            family, n = chain[rng.choice(choices)]
            if SIZES[family] > len(x):
                x = np.r_[x, rng.random(SIZES[family] - len(x))]
            x = x[: SIZES[family]]
    scale = rng.choice([0.035, 0.10, 0.25])
    return family, n, fold(x + scale * rng.normal(size=len(x))), item["id"]


def proposals(archive, records, rng, size=32):
    for i in range(size):
        if i % 8 == 7:
            family = rng.choice(list(COUNTS)).item()
            yield (
                family,
                int(rng.choice(COUNTS[family])),
                rng.random(SIZES[family]),
                None,
            )
        else:
            parent = records[archive.parents(rng)]
            yield mutate(parent, rng, change=i % 3 == 0)


def descriptor(layout):
    # Physical descriptor, independent of genotype and objective.
    p = layout.params
    value = {
        "walls": p[0],
        "dish": p[0],
        "triangle": p[0] - 0.565,
        "shell": p[0] - 0.65,
        "frame": p[1] - 0.25,
        "stack": p[0] - 0.12,
        "box": p[0] - 0.10,
        "cube": p[0] - 0.10,
    }[layout.family]
    width = {"walls": 0.04, "dish": 0.04, "frame": 0.25}.get(layout.family, 0.12)
    return (layout.family, layout.count, min(2, int(value / width)))
