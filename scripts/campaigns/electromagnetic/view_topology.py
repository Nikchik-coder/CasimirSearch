"""Build the offline comparison of the Phase 5 target-grid layouts."""

import csv
import json
from pathlib import Path

import numpy as np
from topology import layout_of

from casimir_search.em.layouts import boundaries


def preview(layout):
    # Remove interior vertices only on planar faces. Retain the actual sampled
    # height map for the two curved profiles. Each pair of triangles is a quad.
    out = []
    for body in boundaries(layout, 24):
        t = body.triangles
        pts = t.reshape(-1, 3)
        if np.ptp(pts, axis=0).min() < 1e-14:
            lo, hi = pts.min(0), pts.max(0)
            a, _ = np.flatnonzero(hi - lo > 1e-14)
            u, v = lo.copy(), hi.copy()
            u[a] = hi[a]
            v[a] = lo[a]
            quads = np.array([[lo, u, hi, v]])
        else:
            quads = t.reshape(-1, 6, 3)[:, [0, 1, 2, 5]]
        out.append(quads.round(7).tolist())
    return out


def data(root):
    out = []
    with (root / "resolution" / "scores.csv").open() as stream:
        extra = list(csv.DictReader(stream))
    for path in (root, root / "channel"):
        records = json.loads((path / "layouts.json").read_text())
        with (path / "scores.csv").open() as stream:
            scores = list(csv.DictReader(stream)) + extra
        for record in records:
            key = record["id"]
            subset = {r["level"]: r for r in scores if r["id"] == key}
            if "target" not in subset:
                continue
            if record["family"] not in ("spline", "dish", "walls", "channel"):
                raise ValueError("No preview for this shape")
            out.append(
                {
                    "id": key,
                    "family": record["family"],
                    "params": record["params"],
                    "surfaces": preview(layout_of(record)),
                    "scores": {
                        level: [
                            float(r["mean"]),
                            float(r["min_mean_null"]),
                            int(r["faces"]),
                            float(r["gap_bound"]),
                            float(r["negative_volume"]),
                        ]
                        for level, r in subset.items()
                        if "_" not in level
                    },
                }
            )
    with (root / "channel" / "scores.csv").open() as stream:
        walls = [
            r
            for r in csv.DictReader(stream)
            if r["id"].startswith("walls-") and r["level"] == "fine"
        ]
    return {
        "finalists": out,
        "gaps": [
            [
                int(r["count"]),
                float(r["id"].split("-")[-1]),
                float(r["mean"]),
                float(r["min_mean_null"]),
            ]
            for r in walls
        ],
    }


def render(root):
    template = Path(__file__).with_name("topology.html").read_text()
    encoded = json.dumps(data(root), allow_nan=False, separators=(",", ":"))
    return template.replace("__DATA__", encoded)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[3] / "results/electromagnetic/topology-01"
    (root / "report.html").write_text(render(root))
