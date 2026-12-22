"""Adaptive disk and narrower throat checks around the observed peaks."""

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from passage_area import job
from passage_limit import task

from casimir_search.em.ring_current import axial, contour


def run(item):
    path, d, kind = item
    if kind == "center":
        z = np.r_[np.linspace(0, 184.5, 124), 184.5 + np.geomspace(0.5, 40000, 144)]
        f = axial(contour("sphere", d, 9), z, 30, 1900 / d, 48, 3)
        np.save(path / f"{d}.center.npy", np.column_stack([z, f]))
        return d, kind, f.min()
    if kind == "field":
        return job((path, d, 2))
    return task((path, "sphere", d, 3 if kind == "ray" else 2, kind))


if __name__ == "__main__":
    path = Path(sys.argv[1])
    trials = [
        (path, d, kind)
        for d in (124, 128, 132, 136, 140, 144, 148)
        for kind in ("field", "disk", "center")
    ]
    trials.extend((path, d, "ray") for d in (40, 60, 128, 132, 136, 140, 144))
    with ProcessPoolExecutor(12) as pool:
        for i, row in enumerate(pool.map(run, trials)):
            print(i, *row)
