"""Portable analysis. Refit on physical lengths and audit the sampling bounds."""

import csv
from collections import defaultdict
from itertools import pairwise
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import linregress

from casimir_search.em.tube_bounds import HC, distance, limit, weighted
from casimir_search.em.tunnels import D, bore

ROOT = Path(__file__).resolve().parents[3] / "results/electromagnetic/tunnels-01"


def read(name):
    def cast(v):
        if not v:
            return None
        try:
            return v if "_" in v else float(v)
        except ValueError:
            return v

    with (ROOT / (name + ".csv")).open() as f:
        return [{k: cast(v) for k, v in r.items()} for r in csv.DictReader(f)]


def emit(name, data):
    with (ROOT / (name + ".csv")).open("w") as f:
        out = csv.DictWriter(f, fieldnames=data[0], lineterminator="\n")
        out.writeheader()
        out.writerows(data)


def paths():
    records = {
        r["path"]: r for tag in ("pair", "refine", "twist", "search") for r in read(tag)
    }
    samples = defaultdict(list)
    for r in read("profiles"):
        samples[r["path"]].append((r["z"], r["N"]))
    return {k: (records[k], *np.array(v).T) for k, v in samples.items()}


def harmonics():
    for i, r in enumerate(read("harmonics")):
        t = np.linspace(-0.5, 0.5, 8001)
        f = np.cos(2 * np.pi * t[:, None] * np.arange(10)) @ np.array(
            [r[f"h{j}"] for j in range(10)]
        )
        z = D * r["scale"] * t
        p = PchipInterpolator(z, f)
        a, b = p.roots(extrapolate=False)
        yield (
            dict(
                **r,
                path=f"wave-{i}",
                span=b - a,
                lo=a,
                hi=b,
                avg=r["negative"] / (b - a),
                amount=r["negative"],
                positive=r["negative"] + r["h0"] * r["scale"] * D,
            ),
            z,
            f,
        )


def fits():
    for name in ("cosine", "drift", "flare", "waves", "spline", 0.002, 0.02, 0.08):
        periodic = isinstance(name, float)
        rows = (
            [r for r in read("period") if r["eps"] == name]
            if periodic
            else [
                r
                for r in read("refine")
                if r["key"].endswith("True") and r["name"] == name
            ]
        )
        for x, y in [("span", "avg"), ("device", "avg"), ("device", "center")]:

            def fit(q, minimum, rows=rows, x=x, y=y, periodic=periodic):
                pts = [r for r in rows if r["q"] == q and r["scale"] >= minimum]
                if len(pts) < 3 or (y == "center" and any(r[y] >= 0 for r in pts)):
                    return
                X, Y = [], []
                for r in pts:
                    span = r["length" if periodic else "span"]
                    X.append(r["scale"] * D if x == "device" else span)
                    Y.append(
                        -r[y]
                        if y == "center"
                        else r["negative"] / span
                        if periodic
                        else r["avg"]
                    )
                a = linregress(np.log(X), np.log(Y))
                return -a.slope, a.stderr

            level = 2 if periodic else 3
            f = fit(level, 32)
            if f:
                others = [
                    fit(*args)[0]
                    for args in [(level - 1, 32), (level, 16), (level, 64)]
                ]
                yield {
                    "family": str(name),
                    "abscissa": x,
                    "magnitude": y,
                    "alpha": f[0],
                    "slope_se": f[1],
                    "coarser": others[0],
                    "from16": others[1],
                    "from64": others[2],
                    "spread": max(abs(v - f[0]) for v in others),
                }


def bounds():
    for r, z, f in [*paths().values(), *harmonics()]:
        if r.get("T") or r["amount"] < 0.1:
            continue
        t = np.linspace(-0.5, 0.5, 2001)
        avg = weighted(
            t, PchipInterpolator(z, f)(t * r["span"] + (r["lo"] + r["hi"]) / 2)
        )
        cap = limit(r["span"], D)
        a, b = distance(r["span"], D, r["amount"])
        yield {
            "path": r["path"],
            "width": r["span"],
            "clamped": avg,
            "bound": cap,
            "fraction": -avg / cap,
            "half_min_nm": a,
            "half_max_nm": b,
        }


def shape_response():
    for r, z, f in paths().values():
        if (
            r["name"] not in ("flare", "cosine", "drift", "waves", "spline")
            or r["scale"] < 16
        ):
            continue
        length = r["scale"] * D
        u = np.linspace(0.1, 0.9, 1001)
        h = 1e-4
        R = bore(r["name"], u)
        d2 = (bore(r["name"], u + h) + bore(r["name"], u - h) - 2 * R) / (
            h * length
        ) ** 2
        pred = HC * 0.028456238 * d2 / R**3
        observed = PchipInterpolator(z, f)(length * (u - 0.5))
        yield {
            "path": r["path"],
            "family": r["name"],
            "scale": r["scale"],
            "center": observed[500],
            "predicted": pred[500],
            "relative_l2": np.linalg.norm(pred - observed) / np.linalg.norm(observed),
        }


def envelope_fits():
    vals = {r["path"]: r for r in read("bounds")}
    cases = read("refine")
    for name in ("cosine", "drift", "flare", "waves", "spline"):
        for initial in (16, 32, 64):
            sample = [
                vals[r["path"]]
                for r in cases
                if r["q"] == 3 and r["name"] == name and r["scale"] >= initial
            ]
            line = linregress(
                np.log([r["width"] for r in sample]),
                np.log([-r["clamped"] for r in sample]),
            )
            yield {
                "family": name,
                "start": initial,
                "alpha": -line.slope,
                "slope_se": line.stderr,
            }


def train():
    rows = read("twist")
    for r in read("pitch"):
        if r["q"] != 2:
            continue
        for q in (2, 3):
            block = [
                v
                for v in rows
                if v["metal"] == "PEC"
                and v["q"] == q
                and v["name"].endswith("_" + str(r["eps"]))
            ]
            for a, b in pairwise(block):
                n = b["scale"] / 3.125
                dn = n - a["scale"] / 3.125
                neg = (b["negative"] - a["negative"]) / dn
                pos = (b["positive"] - a["positive"]) / dn
                yield {
                    "eps": r["eps"],
                    "q": q,
                    "count": n,
                    "path": b["path"],
                    "added_minus": neg,
                    "added_plus": pos,
                    "period_minus": r["negative"],
                    "period_plus": r["positive"],
                    "extra_signed": b["complete"] - n * (r["positive"] - r["negative"]),
                }


if __name__ == "__main__":
    for key, source in (
        ("fits", fits),
        ("bounds", bounds),
        ("curvature", shape_response),
        ("weighted", envelope_fits),
        ("train", train),
    ):
        emit(key, list(source()))
