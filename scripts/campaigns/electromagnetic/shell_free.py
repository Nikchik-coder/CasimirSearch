"""Independent seeded shape searches with paired remeasurement."""

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
from pec_trial import Devices
from scipy.stats import qmc
from shell_field import Level, Series, calibrate

from casimir_search.em.shell import Shell
from casimir_search.strategies import CMA, differential_trials


def shape(parent, tag, x):
    if tag == "zones":
        v = 0.04 * x * x
    else:
        v = (x - 0.5) * (1.8 if tag == "spline" else 1.15)
    return replace(parent, modes=(tag, *map(float, v)))


def explore(q, group, parent, seed, level, *, depth=2):
    """Preserve each representation as a niche through the first refinement."""
    rng = np.random.default_rng(seed)
    retained = {group: parent}
    q.run("screen", level, retained)
    for tag, n in [("zones", 3), ("level", 12), ("spline", 125)]:
        designs = {}
        results = {}

        def evaluate(stage, x, tag=tag, designs=designs, results=results):
            cases = {
                f"{group}-{tag}-{stage}{i}": shape(parent, tag, row)
                for i, row in enumerate(x)
            }
            scores = q.run("screen", level, cases)
            designs.update(cases)
            results.update(scores)
            return np.array(list(scores.values()))

        pop = qmc.Sobol(n, scramble=True, seed=int(rng.integers(2**30))).random_base2(3)
        loss = evaluate("sobol", pop)
        for i in range(depth):
            trial = differential_trials(pop, loss, rng)
            cost = evaluate(f"de{i}.", trial)
            take = cost < loss
            pop[take], loss[take] = trial[take], cost[take]
        cma = CMA(pop[loss.argmin()], 0.11, 8)
        for i in range(depth):
            cma.update(evaluate(f"cma{i}.", cma.propose(rng)))
        for key in sorted(results, key=results.get)[:2]:
            retained[key] = designs[key]
    return retained


def refine(q, group, cases, closed):
    a = q.run("medium", Level(12, 4, 24, 36.0, 6), cases)
    if closed:
        b = q.run("sources", Level(12, 4, 24, 36.0, solver="dual"), cases)
    else:
        b = q.run("linear", Level(10, 4, 24, 36.0, 6, True, solver="bdm"), cases)
    # Include the parent and both methods' best nonzero challenge.
    keys = [key for key in cases if key != group]
    selected = list(dict.fromkeys([group, min(keys, key=a.get), min(keys, key=b.get)]))
    return {key: cases[key] for key in selected}


def confirm(q, cases, closed):
    for n in (14, 18):
        q.run(f"fine{n}", Level(n, 5, 28, 40.0, 6), cases)
        if closed:
            q.run(f"independent{n}", Level(n, 5, 28, 40.0, solver="dual"), cases)
        else:
            q.run(
                f"flux{n - 2}", Level(n - 2, 5, 28, 40.0, 6, True, solver="bdm"), cases
            )


def experiment(q):
    parents = {"A": Shell(0.15)}
    for d in (0.05, 0.10, 0.20):
        parents[f"B{d:.2f}"] = Shell(0.15, port=d, local=True, refit=True)
    for g in (0.10, 0.05, 0.02):
        parents[f"C{g:.2f}"] = Shell(0.15, gap=g, refit=True)
    for seed, (group, parent) in enumerate(parents.items(), 72001):
        closed = group == "A"
        retained = explore(
            q, group, parent, seed, Level(8, 3, 18, 30.0), depth=4 if closed else 2
        )
        confirm(q, refine(q, group, retained, closed), closed)
    q.save("complete")


if __name__ == "__main__":
    with Devices(Path(sys.argv[1])) as lab:
        calibrate(lab, ("rwg", "bdm", "dual"))
        experiment(Series(lab))
