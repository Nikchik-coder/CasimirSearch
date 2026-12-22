"""Numerical error checks and low-dimensional refinement at matched clearance."""

import sys
from dataclasses import replace
from pathlib import Path

from pec_trial import Devices
from shell_cuts import PARENTS, cuts
from shell_field import Level, Series, calibrate
from shells import SIDES, line


def experiment(q):
    controls = line(0.30, PARENTS)
    for n in (10, 14, 18):
        q.run(f"closed{n}", Level(n, 5, 28, 40.0, solver="dual", grade=0.35), controls)
    for label, level in [
        ("source", Level(18, 5, 28, 40.0, solver="dual", grade=0.42)),
        ("frequency", Level(18, 5, 40, 48.0, solver="dual", grade=0.35)),
        ("target", Level(18, 7, 28, 40.0, solver="dual", grade=0.35)),
    ]:
        q.run(label, level, controls)
    for b in SIDES:
        q.run(
            "exact",
            Level(16, 5, 28, 40.0, solver="dual", grade=0.35),
            line(
                b,
                [
                    0.0,
                    b / 2 - 0.01,
                    b / 2 - 0.0025,
                    b / 2,
                    b / 2 + 0.0025,
                    b / 2 + 0.01,
                    b / 2 + 0.35,
                ],
            ),
        )
    # Preserve grid on curved walls by only remeshing the hole neighborhood.
    cases = controls | {
        name: replace(s, local=bool(s.port)) for name, s in cuts([0.15], True).items()
    }
    for n in (10, 14, 18):
        q.run(f"local{n}", Level(n, 5, 28, 40.0, 6), cases)
    for n in (8, 12, 16):
        q.run(f"linear{n}", Level(n, 5, 28, 40.0, 6, True, solver="bdm"), cases)
    for grade in (0.55, 1.1):
        q.run(
            f"edges{grade}",
            Level(18, 5, 28, 40.0, 6, grade=grade),
            cuts([0.15], True, ports=[]),
        )
    for label, level in [
        ("surface-target", Level(18, 7, 28, 40.0, 6)),
        ("surface-frequency", Level(18, 5, 40, 48.0, 6)),
        ("surface-flip", Level(18, 5, 28, 40.0, 6, True)),
    ]:
        q.run(label, level, cases)
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab, ("rwg", "bdm", "dual"))
        experiment(Series(lab))
