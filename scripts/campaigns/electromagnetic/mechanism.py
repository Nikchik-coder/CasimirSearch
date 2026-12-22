"""All 63 nonempty subsets of the Phase 5 winner and the seven rim gaps."""

import argparse
from pathlib import Path

import numpy as np
from enclosure_field import Lab, Study, entire, rule
from topology_field import calibration

from casimir_search.em.enclosure import Case
from casimir_search.em.manybody import irreducible, orders

GAPS = (0.3, 0.2, 0.1, 0.075, 0.05, 0.025, 0.01)


def reference(gap=0.1):
    return Case("channel", 6, (gap, 2.6), floor=gap)


def experiment(lab):
    s = Study(lab)
    subsets = {
        f"mask-{i:02}": (reference(), i)
        for i in sorted(range(1, 64), key=lambda j: (j.bit_count(), j))
    }
    for label, setting in [
        ("fine", rule(46, 10, 32)),
        ("rim", rule(46, 10, 32, mode="adaptive")),
        ("mesh50", rule(50, 10, 32)),
    ]:
        results = s.run(label, setting, subsets)
        for quantity in ("mean", "axial_mean_null"):
            terms = irreducible(
                {mask: results[k][quantity] for k, (_, mask) in subsets.items()}, 6
            )
            values = orders(terms)
            np.testing.assert_allclose(
                values.sum(), results["mask-63"][quantity], atol=1e-12, rtol=0
            )
            print(label, quantity, values, "sum", values.sum(), flush=True)
    gaps = entire({f"gap-{g}": reference(g) for g in GAPS})
    for label, setting in [
        ("fine", rule(46, 10, 32)),
        ("edge38", rule(38, 10, 32, mode="adaptive")),
        ("rim", rule(46, 10, 32, mode="adaptive")),
        ("edge52", rule(52, 10, 32, mode="adaptive", flip=True)),
        ("mesh50", rule(50, 10, 32)),
    ]:
        results = s.run(label, setting, gaps)
        print(label, {k: r["mean"] for k, r in results.items()}, flush=True)
    s.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    with Lab(parser.parse_args().root) as lab:
        calibration(lab)
        experiment(lab)
