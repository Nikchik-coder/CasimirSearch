"""Characterize the welded family before any search over shape coefficients."""

import sys
from pathlib import Path

from pec_trial import Devices
from shell_field import Level, Series, calibrate

from casimir_search.em.rounded_family import seed_k
from casimir_search.em.shell import Shell

SIDES = (0.3, 0.45, 0.6, 0.9)


def name(b, k):
    return f"A{round(100 * b)}-{k:.7f}"


def line(b, ks):
    return {name(b, k): Shell(k, b) for k in ks}


def experiment(q):
    controls = line(0.30, [0.15, 0.0, 0.50])
    for n in (8, 12, 18):
        q.run(f"reference{n}", Level(n, 5, 28, 40.0, 6), controls)
    for b in SIDES:
        ks = seed_k(b)
        coarse = Level(10, 4, 22, 32.0, 5)
        first = line(b, ks)
        scores = q.run("grid", coarse, first)
        i = ks.index(first[min(scores, key=scores.get)].k)
        local = [(ks[j] + ks[j + 1]) / 2 for j in [i - 1, i] if 0 <= j < len(ks) - 1]
        trial = line(b, local)
        scores.update(q.run("midpoint", coarse, trial))
        all_cases = first | trial
        top = [all_cases[k].k for k in sorted(scores, key=scores.get)[:3]]
        chosen = line(b, [b / 2, 0.0, b / 2 + 0.35, *top])
        for n in (14, 18):
            q.run(f"fine{n}", Level(n, 5, 28, 40.0, 6), chosen)
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab)
        experiment(Series(lab))
