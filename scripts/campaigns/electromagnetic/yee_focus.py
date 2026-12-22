"""Separate changes in the bulk volume grid and near the conducting rims."""

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

from pec_trial import Devices
from yee_finalists import nominees
from yee_study import Settings, calibration, inputs, schedule

from casimir_search.em.yee import grid, wall_blocks


@dataclass(frozen=True)
class Focus(Settings):
    edge: float = 0.012


def series(boxes):
    for density, edge in ((18, 0.012), (18, 0.006), (18, 0.003), (24, 0.006)):
        label = f"core{density}-edge{edge}"
        admitted = []
        for k, (_, faces) in boxes.items():
            axes = list(grid(faces, density, 8, edge=edge))
            n = sum(b.size for b in wall_blocks(faces, axes))
            if n <= 18100:
                admitted.append(k)
            elif k in inputs():
                raise ValueError(f"{label} cannot fit {k}")
            else:
                print("Excluded before scoring", k, label, n, flush=True)
        yield label, Focus(density, edge=edge), admitted


def experiment(lab, source):
    boxes = nominees(json.loads((source.parent / "box-01/study.json").read_text()))
    chosen = inputs()
    chosen.update({k: v for k, v in boxes.items() if v[0] == 0.30 and k != "A0-0-00"})
    schedule(lab, chosen, series(chosen))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    with Devices(args.root) as lab:
        calibration(lab)
        experiment(lab, args.root)
