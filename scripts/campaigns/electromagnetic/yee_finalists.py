"""Reevaluate the winners, the original reference and the leading count controls."""

import argparse
import json
from pathlib import Path

import numpy as np
from pec_trial import Devices
from yee_study import Settings, calibration, schedule

from casimir_search.em.counts import layered
from casimir_search.em.enclosure import Case, area
from casimir_search.em.walls import surfaces
from casimir_search.em.yee import Rectangle, grid, wall_blocks


def rectangle(body):
    xyz = body.triangles.reshape(-1, 3)
    lo, hi = xyz.min(0), xyz.max(0)
    d = hi - lo
    np.testing.assert_allclose(np.prod(d[d > 1e-12]), area(body), rtol=0, atol=2e-10)
    return Rectangle(tuple(lo.round(12)), tuple(hi.round(12)))


def steps(body, count):
    """Approximate x(y), invariant along z, by joined PEC facets with exact y span."""
    p = body.triangles.reshape(-1, 3)
    lo, hi = p.min(0), p.max(0)
    ys = np.linspace(lo[1], hi[1], count + 1)
    slope, offset = np.polyfit(p[:, 1], p[:, 0], 1)
    np.testing.assert_allclose(p[:, 0], offset + slope * p[:, 1], atol=1e-12, rtol=0)
    xs = offset + slope * 0.5 * (ys[1:] + ys[:-1])
    for i, x in enumerate(xs):
        yield Rectangle((x, ys[i], lo[2]), (x, ys[i + 1], hi[2]))
        if i:
            a, b = sorted([x, xs[i - 1]])
            yield Rectangle((a, ys[i], lo[2]), (b, ys[i], hi[2]))


def nominees(study):
    if study["stage"] != "complete":
        raise ValueError("Need completed target scores")
    boxes = {}
    for key in ["A0-0-00", *[f"A{i}" for i in range(4)], "B0"]:
        options = [
            r
            for r in study["records"]
            if r["level"] == "target" and r["name"].startswith(key)
        ]
        winner = min(
            options, key=lambda r: r["mean" if key.startswith("A") else "min_mean_null"]
        )
        name = winner["name"]
        case = Case(**study["designs"][name])
        walls = list(surfaces(case, winner["cells"], False))
        if key == "B0":
            # Use two discretizations of the small tilt, with an explicit
            # connector at every step. The other five rectangles are exact.
            fixed = [rectangle(b) for j, b in enumerate(walls) if j != 2]
            for m in (3, 6):
                boxes[f"{name}-steps{m}"] = (
                    case.side,
                    fixed + list(steps(walls[2], m)),
                )
        else:
            boxes[name] = (case.side, list(map(rectangle, walls)))
    for n in (2, 12, 16):
        bodies, _ = layered(Case("nested", n), 40)
        boxes[f"nested-{n}"] = (0.3, list(map(rectangle, bodies)))
    return boxes


def series(boxes):
    for density, grading in ((12, 0.0), (16, 0.0), (14, 0.55), (18, 0.55)):
        label = ("graded" if grading else "uniform") + str(density)
        for k, (_, faces) in boxes.items():
            axes = list(grid(faces, density, 8, grading))
            edges = sum(b.size for b in wall_blocks(faces, axes))
            if edges > 18500:
                raise ValueError((k, density, edges))
        yield label, Settings(density, grading=grading), boxes


def experiment(lab, source):
    boxes = nominees(json.loads((source.parent / "box-01/study.json").read_text()))
    schedule(lab, boxes, series(boxes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    with Devices(args.root) as lab:
        calibration(lab)
        experiment(lab, args.root)
