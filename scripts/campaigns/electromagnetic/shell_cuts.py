"""Access along z and segmentation on the three analytic parent shapes."""

import sys
from pathlib import Path

from pec_trial import Devices
from shell_field import Level, Series, calibrate
from shells import line

from casimir_search.em.shell import Shell

PORTS = (0.05, 0.10, 0.20)
GAPS = (0.10, 0.05, 0.02, 0.01)
PARENTS = (0.15, 0.0, 0.50)


def cuts(ks, refit, ports=PORTS, gaps=GAPS):
    return {
        f"{s.kind}{s.gap + s.port:.2f}-{s.k:.7f}" + ("-fit" if refit else ""): s
        for k in ks
        for s in [
            *[Shell(k, port=d, refit=refit) for d in ports],
            *[Shell(k, gap=g, refit=refit) for g in gaps],
        ]
    }


def experiment(q):
    fixed = cuts(PARENTS, False)
    for n in (8, 12, 16):
        q.run(f"fixed{n}", Level(n, 5, 26, 38.0, 6), line(0.3, PARENTS) | fixed)
    cases = cuts(
        (0.0, 0.075, 0.125, 0.15, 0.175, 0.225, 0.325, 0.425, 0.50),
        True,
        gaps=GAPS[:-1],
    )
    scores = q.run("cut-grid", Level(10, 4, 22, 32.0, 5), cases)
    groups = sorted({x.split("-")[0] for x in cases})
    best = {
        k: cases[k]
        for g in groups
        for k in sorted([x for x in cases if x.startswith(g)], key=scores.get)[:2]
    }
    best.update(cuts([0.15], True))
    for n in (12, 16):
        q.run(f"fit{n}", Level(n, 5, 26, 38.0, 6), best)
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab)
        experiment(Series(lab))
