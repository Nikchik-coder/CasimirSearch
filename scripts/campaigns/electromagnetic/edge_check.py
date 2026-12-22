"""Resolve the six-face knee, remove outer caps in place and fix roof width."""

import argparse
from pathlib import Path

from enclosure_field import Lab, Study, entire, rule
from mechanism import GAPS, reference
from topology_field import calibration

from casimir_search.em.enclosure import Case


def experiment(lab):
    s = Study(lab)
    count = entire({f"nested-{n}": Case("nested", n) for n in (6, 8, 12, 16, 20, 32)})
    for n in (8, 12, 16, 20, 32):
        count[f"inner-{n}"] = (Case("nested", n), 63)
    for level, setting in [("medium", rule(36, 8, 24)), ("fine", rule(50, 10, 32))]:
        result = s.run(level, setting, count)
        print(level, {k: r["mean"] for k, r in result.items()}, flush=True)
    fixed = {}
    for g in GAPS[2:]:
        h = 1 - 2 * g
        # The width of each roof stays sqrt(6.28). Pay for taller side
        # walls and larger caps by shortening the walls in y.
        fixed[f"fixed-{g}"] = Case("channel", 6, (g, (9 - 6.28 - h * h) / h), floor=g)
    for label, setting in [
        ("medium", rule(36, 8, 24)),
        ("fine", rule(50, 10, 32)),
        ("rim", rule(46, 10, 32, mode="adaptive")),
    ]:
        result = s.run(label, setting, entire(fixed))
        print(label, {k: r["mean"] for k, r in result.items()}, flush=True)
    # Higher spatial and frequency resolution at matched adaptive connectivity.
    small = entire({f"gap-{g}": reference(g) for g in (0.1, 0.05, 0.025, 0.01)})
    for label, setting in [
        ("edge48", rule(48, 10, 32, mode="adaptive")),
        ("target", rule(48, 16, 44, mode="adaptive", cutoff=44.0)),
    ]:
        result = s.run(label, setting, small)
        print(label, {k: r["mean"] for k, r in result.items()}, flush=True)
    s.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    with Lab(parser.parse_args().root) as lab:
        calibration(lab)
        experiment(lab)
