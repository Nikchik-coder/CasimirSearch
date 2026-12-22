"""Independent volume Maxwell comparisons on seam-aligned nonuniform grids."""

import argparse
import hashlib
import json
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from time import perf_counter

import numpy as np
import pec_trial
from mechanism import GAPS
from pec_trial import Devices, checkpoint

from casimir_search.em.ranking import scores
from casimir_search.em.yee import Rectangle, volume


@dataclass(frozen=True)
class Settings:
    density: int
    count: int = 6
    period: float = 8.0
    order: int = 28
    cutoff: float = 32.0
    spacing: float = 0.32
    grading: float = 0.0
    mask: int | None = None


def cuboid(gap):
    """Specify physical endpoints directly, independently of any RWG mesh."""
    h = 0.5 - gap
    w = np.sqrt(9 - 5.2 * h - 4 * h * h) / 2
    if gap == 0:
        w = 0.5
    faces = []
    for d in (-0.5, 0.5):
        y = 0.5 if not gap else 1.3
        faces.extend(
            [
                Rectangle((-w, -w, d), (w, w, d)),
                Rectangle((d, -y, -h), (d, y, h)),
                Rectangle((-h, d, -h), (h, d, h)),
            ]
        )
    return faces


def inputs():
    boxes = {"closed": (0.3, cuboid(0.0))}
    boxes.update({f"gap-{g}": (0.3, cuboid(g)) for g in GAPS})
    return boxes


def key_for(rectangles, side, setting):
    return hashlib.sha256(
        json.dumps(
            [[asdict(r) for r in rectangles], side, asdict(setting)],
            sort_keys=True,
            allow_nan=False,
        ).encode()
    ).hexdigest()


def solve(key, faces, side, rule):
    start = perf_counter()
    runtime = pec_trial.device
    pool = runtime.xp.get_default_memory_pool()
    pool.free_all_blocks()
    tensor, info = volume(faces, side, runtime=runtime, **asdict(rule))
    u = tensor[:, 0, 0]
    return dict(
        **info,
        **scores(tensor, side**3),
        key=key,
        average=tensor.mean(0).tolist(),
        sd=float(u.std()),
        low=float(u.min()),
        high=float(u.max()),
        seconds=perf_counter() - start,
        pool=pool.total_bytes(),
        device=pec_trial.card,
    )


def compare(faces, kw, reference):
    result, _ = volume(faces, 0.3, **kw, runtime=pec_trial.device)
    np.testing.assert_allclose(result, reference, atol=2e-10, rtol=1e-10)
    return float(np.max(abs(result - reference)))


def calibration(lab):
    checks = {}
    for name, g in [("weld", 0.0), ("open", 0.1)]:
        kw = asdict(Settings(4, count=3, period=5.0, order=8))
        faces = cuboid(g)
        ref, _ = volume(faces, 0.3, **kw)
        jobs = [w.submit(compare, faces, kw, ref) for w in lab.workers]
        checks[name] = [j.result() for j in jobs]
    checkpoint(lab.root / "calibration.json", checks)
    print("Pointwise volume errors", checks, flush=True)


def schedule(lab, boxes, series):
    rows = []
    settings = {}
    cases = {
        k: {"side": side, "walls": [asdict(f) for f in faces]}
        for k, (side, faces) in boxes.items()
    }

    def save(stage):
        checkpoint(
            lab.root / "study.json",
            {"stage": stage, "designs": cases, "rules": settings, "records": rows},
        )

    def run(label, setting, selected):
        settings[label] = asdict(setting)
        order = []
        todo = {}
        for name in selected:
            side, faces = boxes[name]
            key = key_for(faces, side, setting)
            order.append(key)
            if key not in lab.cache:
                todo[key] = (key, faces, side, setting)
        result = lab.batch(order, todo, solve)
        rows.extend(
            dict(name=k, level=label, **r)
            for k, r in zip(selected, result, strict=True)
        )
        save(label)
        print(
            label,
            [
                (k, round(r["mean"], 7), r["edges"], round(r["seconds"], 1))
                for k, r in zip(selected, result, strict=True)
            ],
            flush=True,
        )

    for args in series:
        run(*args)
    save("complete")


def sweep(boxes):
    for density in (10, 14, 18):
        yield (f"uniform{density}", Settings(density), boxes)
    chosen = [
        k for k in boxes if k in ("closed", "gap-0.1", "gap-0.01", "gap-0.025")
    ] or list(boxes)
    fine = Settings(18, grading=0.55)
    yield ("graded14", replace(fine, density=14), boxes)
    yield ("graded18", fine, boxes)
    yield ("period", replace(fine, period=10.0), chosen)
    yield ("frequency", replace(fine, order=40, cutoff=40.0, spacing=0.26), chosen)
    yield ("probes", replace(fine, count=8), chosen)


def experiment(lab):
    boxes = inputs()
    schedule(lab, boxes, sweep(boxes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    with Devices(parser.parse_args().root) as lab:
        calibration(lab)
        experiment(lab)
