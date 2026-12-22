"""Contract the bump support twice and test the enclosure at higher collocation density."""

import sys
from pathlib import Path

from pec_trial import Devices
from shell_field import Level, Series, calibrate

from casimir_search.em.radial import ORBIT
from casimir_search.em.shell import Shell


def experiment(q):
    parent = {"offset": Shell(0.15)}
    cases = {
        f"{orbit}-{width}-{amp}": Shell(
            0.15, modes=("bump", amp, ORBIT.index(orbit), width)
        )
        for orbit in sorted(set(ORBIT))
        for width in (0.07, 0.035)
        for amp in (0.0025, 0.00125)
    }
    for n in (14, 18):
        q.run(
            f"dual{n}",
            Level(n, 5, 28, 40.0, solver="dual", spectral=True),
            parent | cases,
        )
        q.run(f"rwg{n}", Level(n, 5, 28, 40.0, 6), parent | cases)
    benchmark = parent | {
        "sphere": Shell(0.0),
        "cube": Shell(0.50),
        "ball": Shell(0.15, target="ball"),
    }
    for n in (20, 22):
        q.run(
            f"analytic{n}",
            Level(n, 6, 36, 48.0, grade=0.32, solver="dual", spectral=True),
            benchmark,
        )
    q.run(
        "correlated",
        Level(22, 6, 40, 48.0, grade=0.38, solver="dual", spectral=True, bound=True),
        parent | {"sphere": Shell(0.0)},
    )
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab, ("rwg", "dual"))
        experiment(Series(lab))
