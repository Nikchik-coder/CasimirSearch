"""High resolution endpoint checks, periodic limits, tensor and aperture-area profiles."""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from casimir_search.em.bore import experiment, mesh, raygrid
from casimir_search.em.passage import Section, solve


def task(job):
    dest, name, hole, q, kind = job
    r, p, n = mesh(name, hole, q)
    z = raygrid(p, 1, np.empty(0))
    cut = max(10, 1740 / hole)
    if kind == "ray":
        result, arr = experiment(name, hole, q)
        v = result["local"]
    elif kind == "limit":
        f, _ = solve(Section(r, 1), p, n, cut, count=0)
        arr = np.column_stack([z, f[:, 0, 0]])
        v = arr[:, 1].min()
    else:
        x = np.linspace(0, hole / 2 - 1, 17)
        arr = np.column_stack([x, np.zeros((len(x), 8))])
        for m in range(10):
            data, _ = solve(Section(r, m), p, n, cut, radii=x, axis_only=False)
            arr[:, 1:] += data[len(z) // 2]
        v = arr[:, [1, 2, 5, 6]].sum(1).min()
    if not np.isfinite(arr).all():
        raise ArithmeticError(job)
    np.save(dest / f"{name}.{hole}.{q}.{kind}.npy", arr)
    return name, hole, q, kind, v


def trials(names):
    for name in names:
        yield name, 80, 4, "ray"
        for q in (1, 2):
            yield name, 80, q, "limit"
            yield name, 80, q, "disk"
    for name, hole in [("sphere", 120), ("sphere", 210), ("tube", 120), ("wave", 120)]:
        yield name, hole, 1, "limit"
    for hole in (100, 120, 140, 160, 180, 200, 210, 220, 230, 240):
        for q in (1, 2):
            yield "sphere", hole, q, "disk"


if __name__ == "__main__":
    root = Path(sys.argv[1])
    names = json.loads((root.parent / "passage-de-01" / "names.json").read_text())
    with ProcessPoolExecutor(12) as pool:
        for i, row in enumerate(pool.map(task, ((root, *p) for p in trials(names)))):
            print(i, *row)
