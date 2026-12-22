"""Fresh search in each fixed target and one equal-volume comparison."""

import sys
from pathlib import Path

from pec_trial import Devices
from shell_field import Level, Series, calibrate
from shell_free import confirm, explore, refine

from casimir_search.em.shell import Shell
from casimir_search.em.targets import ASPECTS


def experiment(q):
    parents = {
        f"cube{int(side * 100)}": Shell(side / 2, side) for side in (0.45, 0.60, 0.90)
    }
    parents.update({k: Shell(0.15, target=k) for k in ASPECTS})
    for seed, (name, s) in enumerate(parents.items(), 72008):
        retained = explore(
            q, name, s, seed, Level(8, 3, 18, 30.0, solver="dual"), depth=1
        )
        chosen = refine(q, name, retained, True)
        confirm(q, chosen, True)
        q.run(
            "accuracy",
            Level(18, 6, 36, 46.0, grade=0.40, solver="dual", spectral=True),
            chosen,
        )
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab, ("rwg", "dual"))
        experiment(Series(lab))
