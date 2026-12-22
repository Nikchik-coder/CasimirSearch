"""Independent seeded (mu+lambda) searches for four target sizes and two losses."""

import argparse
from pathlib import Path

import numpy as np
from enclosure_field import Lab, Study, entire, rule
from topology_field import calibration

from casimir_search.em.enclosure import Case
from casimir_search.em.walls import DIM, seed

SIDES = (0.30, 0.45, 0.60, 0.90)
CAMPAIGNS = {"A": ("mean", 610041), "B": ("min_mean_null", 610088)}
POP = 14
GENERATIONS = 7


class Population:
    def __init__(self, name, index):
        self.prefix = f"{name}{index}"
        self.side = SIDES[index]
        self.metric, base = CAMPAIGNS[name]
        self.rng = np.random.default_rng(base + index * 100)
        self.genes = {}
        self.ranked = []

    def draw(self, i, generation):
        rng = self.rng
        if not generation and i < 4:
            return seed((2.6, 1.05, 1.8, 2.95)[i])
        if not generation:
            p = seed(rng.uniform(1.05, 2.95)).reshape(6, -1)
            p[:2, 5:] = rng.uniform(-1, 1, (2, 3))
            if i >= 7:
                p[:, 2:5] = rng.normal(0, 0.27, (6, 3))
                p[:, 0:2] = rng.normal(0, 0.10, (6, 2))
                p[2:, 6:] = rng.uniform(-0.3, 0.3, (4, 2))
            return np.clip(p.ravel(), -1, 1)
        # Recombine two of the five best parents and mutate a subset. Also
        # reserve a direct mutation of the winner and a symmetric proposal.
        elite = self.ranked[:5]
        for _ in range(80):
            a, b = rng.choice(elite, 2, replace=False)
            x = self.genes[self.ranked[0] if i < 4 else a].copy()
            if i >= 4:
                x = np.where(rng.random(DIM) < 0.25, self.genes[b], x)
            scale = 0.5 * (0.79**generation)
            ids = rng.choice(DIM, rng.integers(1, 9), replace=False)
            x[ids] += scale * rng.normal(size=len(ids))
            p = x.reshape(6, -1)
            if i % 4 == 0:
                p[:, 0:5] = 0  # flat rectangular faces with free spans
                p[2:4, 5] = rng.uniform(-1, 1, 2)
            if i % 4 == 1:
                p[1::2] = p[::2]
            x = np.clip(x, -1, 1)
            if not any(np.array_equal(x, y) for y in self.genes.values()):
                return x
        raise RuntimeError("Unable to propose a distinct child")

    def batch(self, generation):
        out = {}
        for i in range(POP):
            key = f"{self.prefix}-{generation}-{i:02}"
            x = self.draw(i, generation)
            self.genes[key] = x
            out[key] = Case("walls", 6, tuple(x.tolist()), self.side)
        return out

    def rank(self, scores):
        self.ranked = sorted(self.genes, key=lambda k: scores[k][self.metric])


def experiment(lab):
    s = Study(lab)
    groups = [Population(name, i) for i in range(len(SIDES)) for name in CAMPAIGNS]
    all_cases = {}
    scores = {}
    for generation in range(GENERATIONS):
        batch = {k: c for group in groups for k, c in group.batch(generation).items()}
        all_cases.update(batch)
        scores.update(s.run("screen", rule(24, 5, 16), entire(batch)))
        for group in groups:
            group.rank(scores)
        print(
            "Leaders",
            [(p.ranked[0], scores[p.ranked[0]][p.metric]) for p in groups],
            flush=True,
        )

    def subset(keys):
        return entire({k: all_cases[k] for k in keys})

    controls = [f"A{i}-0-00" for i in range(len(SIDES))]
    shortlist = controls + [k for p in groups for k in p.ranked[:5]]
    medium = s.run("medium", rule(38, 8, 24, mode="adaptive"), subset(shortlist))
    chosen = list(controls)
    for p in groups:
        keys = sorted(p.ranked[:5], key=lambda k: medium[k][p.metric])
        chosen.extend(keys[:2])
    fine = s.run("fine", rule(46, 10, 32), subset(chosen))
    final = list(controls)
    for p in groups:
        k = min((k for k in fine if k in p.genes), key=lambda k: fine[k][p.metric])
        final.append(k)
    for level, setting in [
        ("edge", rule(50, 10, 32, mode="adaptive", flip=True)),
        ("target", rule(48, 14, 40, cutoff=40.0)),
    ]:
        results = s.run(level, setting, subset(final))
        print(
            level,
            {k: (r["mean"], r["min_mean_null"]) for k, r in results.items()},
            flush=True,
        )
    s.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    with Lab(parser.parse_args().root) as lab:
        calibration(lab)
        experiment(lab)
