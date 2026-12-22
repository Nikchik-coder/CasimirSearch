"""Direct interior Maxwell collocation on the exact closed surfaces."""

import sys
from pathlib import Path

from pec_trial import Devices
from shell_field import Level, Series, calibrate
from shells import line


def experiment(q):
    controls = line(0.30, [0.15, 0.0, 0.50])
    for method in ("dual", "dipole"):
        for n in (6, 10, 14, 18):
            q.run(
                f"{method}{n}",
                Level(n, 4, 24, 34.0, solver=method, grade=0.35),
                controls,
            )
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab, ("dual", "dipole"))
        experiment(Series(lab))
