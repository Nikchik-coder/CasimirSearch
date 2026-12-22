"""Subset cross-check with a single frozen volume grid per resolution."""

import argparse
from dataclasses import asdict, replace
from pathlib import Path

from pec_trial import Devices, checkpoint
from yee_study import Settings, calibration, cuboid, key_for, solve

from casimir_search.em.manybody import irreducible, orders


def experiment(lab):
    physical = cuboid(0.1)
    faces = [physical[i] for i in (0, 3, 1, 4, 2, 5)]
    rows = []
    settings = {"uniform14": Settings(14), "graded18": Settings(18, grading=0.55)}
    data = {
        "designs": {
            f"mask-{mask:02}": {"side": 0.3, "included": mask} for mask in range(1, 64)
        },
        "walls": [asdict(f) for f in faces],
        "rules": {k: asdict(v) for k, v in settings.items()},
        "records": rows,
    }
    for level, rule in settings.items():
        masks = sorted(range(1, 64), key=lambda j: (j.bit_count(), j))
        todo = {}
        order = []
        for mask in masks:
            actual = replace(rule, mask=mask)
            key = key_for(faces, 0.3, actual)
            order.append(key)
            if key not in lab.cache:
                todo[key] = (key, faces, 0.3, actual)
        results = lab.batch(order, todo, solve)
        rows.extend(
            dict(name=f"mask-{m:02}", level=level, mask=m, **r)
            for m, r in zip(masks, results, strict=True)
        )
        for metric in ("mean", "axial_mean_null"):
            terms = irreducible(
                {m: r[metric] for m, r in zip(masks, results, strict=True)}, 6
            )
            print(level, metric, orders(terms), terms.sum(), flush=True)
        checkpoint(lab.root / "study.json", dict(stage=level, **data))
    checkpoint(lab.root / "study.json", dict(stage="complete", **data))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    with Devices(parser.parse_args().root) as lab:
        calibration(lab)
        experiment(lab)
