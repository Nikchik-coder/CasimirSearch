"""Two common separation floors, three controlled sequences and all Platonic solids."""

import argparse
from pathlib import Path

from enclosure_field import Lab, Study, entire, rule
from topology_field import calibration

from casimir_search.em.counts import COUNTS, REGULAR
from casimir_search.em.enclosure import Case


def designs():
    for g in (0.1, 1.0):
        for n in COUNTS:
            for family in (
                ["nested", "asymmetric", "segments"]
                + (["concentric"] if n >= 12 else [])
                + ([REGULAR[n]] if n in REGULAR else [])
            ):
                yield f"{family}-{n}-{g}", Case(family, n, floor=g)


def experiment(lab):
    s = Study(lab)
    cases = entire(dict(designs()))
    for level, setting in [("low", rule(30, 6, 20)), ("high", rule(42, 8, 28))]:
        result = s.run(level, setting, cases)
        for g in (0.1, 1.0):
            for n in COUNTS:
                best = min(
                    (k for k, (c, _) in cases.items() if c.count == n and c.floor == g),
                    key=lambda k: result[k]["mean"],
                )
                print(level, best, result[best]["mean"], flush=True)
    s.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    with Lab(parser.parse_args().root) as lab:
        calibration(lab)
        experiment(lab)
