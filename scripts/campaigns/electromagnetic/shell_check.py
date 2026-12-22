"""One-sided derivative map, Fourier probes and superellipsoid screen."""

import sys
from pathlib import Path

from pec_trial import Devices
from shell_field import Level, Series, calibrate

from casimir_search.em.radial import ORBIT
from casimir_search.em.shell import Shell


def experiment(q):
    base = {"offset": Shell(0.15)}
    bumps = {
        f"b{i:02d}": Shell(0.15, modes=("bump", 0.005, i)) for i in range(len(ORBIT))
    }
    reps = sorted(set(ORBIT))
    ids = [ORBIT.index(o) for o in reps]
    tests = base | {f"b{i:02d}": bumps[f"b{i:02d}"] for i in ids}
    extra = {f"half{i:02d}": Shell(0.15, modes=("bump", 0.0025, i)) for i in ids}
    controls = base | {"sphere": Shell(0.0), "cube": Shell(0.50)}
    shapes = {
        f"p{p}": Shell(0.15, modes=("power", p))
        for p in (3, 4, 6, 8, 10, 12, 16, 24, 32)
    }
    shapes.update({f"pit{i}": Shell(0.15, modes=("pit", 0.012, i)) for i in ids})
    shapes.update(
        {f"wave{n}": Shell(0.15, modes=("wave", 0.025, n)) for n in (3, 5, 8)}
    )
    shapes.update(
        {
            f"zone{i}": Shell(0.15, modes=("zones", *v))
            for i, v in enumerate(
                ((0.03, 0.0, 0.0), (0.0, 0.03, 0.0), (0.0, 0.0, 0.03))
            )
        }
    )
    q.run("map", Level(10, 4, 22, 34.0, solver="dual"), base | bumps)
    for n in (12, 16, 18):
        q.run(
            f"dual{n}",
            Level(n, 5, 28, 40.0, solver="dual", spectral=True),
            controls | tests | extra | (shapes if n != 16 else {}),
        )
    for n in (10, 14, 18):
        q.run(f"mesh{n}", Level(n, 5, 26, 38.0, 6), tests | (shapes if n != 14 else {}))
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab, ("rwg", "dual"))
        experiment(Series(lab))
