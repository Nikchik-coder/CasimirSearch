"""Two independent searches sharing fixed controls and a batched score provider."""

from dataclasses import dataclass

import numpy as np
from scipy.stats import qmc

from casimir_search.em.contacts import DIMENSIONS, decode
from casimir_search.strategies import CMA, differential_trials

SEEDS = (410041, 410088)
CHARTS = tuple(DIMENSIONS)


@dataclass(frozen=True)
class Proposal:
    run: int
    chart: str
    genes: np.ndarray
    label: str = ""

    def nets(self):
        return decode(self.chart, self.genes)


def controls():
    for depth in range(8):
        x = np.zeros(9)
        x[4] = np.sqrt(depth / 30.0)
        yield Proposal(0, "pocket", x, f"dent-{depth:02}" if depth else "flat")
    # Opposite corners, separated along the diagonal, for a two-lobe seed.
    x = np.zeros(9)
    x[[0, 8]] = [0.55, 0.61]
    yield Proposal(0, "pocket", x, "double")
    x = np.zeros(24)
    x[[0, 2, 20, 22]] = [0.51, 0.59, 0.56, 0.63]
    yield Proposal(0, "corner", x, "four")


def scramble(seed, power):
    # Allocate each chart a stratum in one auxiliary coordinate. The second
    # selects broad, near-flat or depression-focused scales within that chart.
    unit = qmc.Sobol(
        max(DIMENSIONS.values()) + 2, scramble=True, seed=seed
    ).random_base2(power)
    for u in unit:
        name = CHARTS[int(len(CHARTS) * u[0])]
        x = u[2 : 2 + DIMENSIONS[name]].copy()
        if u[1] < 0.35 and name != "center":
            center = {"pocket": 4, "corner": 11, "channel": 10, "ledge": 11}[name]
            depth = 0.03 + (0.5 - x[center]) * 0.04
            x *= 0.005 + 0.22 * (u[1] / 0.35) ** 2
            x[center] = np.sqrt(depth / 0.3)
        else:
            x *= 0.025 + 0.975 * u[1] ** 2
        yield Proposal(seed, name, x)


def run_campaign(submit, *, power=11, population=20, generations=50, rounds=50):
    """Call submit(stage, generation, proposals) for ordered batch losses."""
    common = list(controls())
    scores = submit("seed", 0, common)
    archive = list(zip(common, scores, strict=True))
    rng = {r: np.random.default_rng(r + 1000) for r in SEEDS}
    for r in SEEDS:
        sobol = list(scramble(r, power))
        for i in range(0, len(sobol), 64):
            batch = sobol[i : i + 64]
            archive.extend(zip(batch, submit("A", i // 64, batch), strict=True))

    # Each (run, chart) has its own parents, fitness and guaranteed DE quota.
    islands = {}
    for run in SEEDS:
        for chart in CHARTS:
            pool = [
                (p, loss) for p, loss in archive if p.run == run and p.chart == chart
            ]
            pool.sort(key=lambda t: t[1])
            seeds = [(p, loss) for p, loss in archive if not p.run and p.chart == chart]
            k = population - len(seeds)
            if k < 4 or len(pool) < k:
                raise ValueError("Insufficient independent parents")
            # Reserve three positions for broadly sampled geometries.
            extra = rng[run].choice(np.arange(k - 3, len(pool)), 3, replace=False)
            selected = seeds + pool[: k - 3] + [pool[i] for i in extra]
            islands[run, chart] = (
                np.stack([p.genes for p, _ in selected]),
                np.array([v for _, v in selected], float),
            )

    seen = {(p.chart, p.genes.round(13).tobytes()) for p, _ in archive}
    for generation in range(generations):
        proposals = []
        for (r, c), (x, loss) in islands.items():
            trial = differential_trials(x, loss, rng[r])
            # Sparse parents can agree exactly in some crossed coordinates.
            # Replace identical offspring to avoid wasting a field evaluation.
            for j, u in enumerate(trial):
                if (c, u.round(13).tobytes()) in seen:
                    trial[j] = np.clip(0.97 * u + 0.03 * rng[r].random(len(u)), 0, 1)
                seen.add((c, trial[j].round(13).tobytes()))
            proposals.extend(Proposal(r, c, u) for u in trial)
        values = submit("B", generation, proposals)
        for i, (x, loss) in enumerate(islands.values()):
            sl = slice(population * i, population * (i + 1))
            candidates = np.stack([p.genes for p in proposals[sl]])
            y = np.asarray(values[sl])
            keep = y < loss
            x[keep] = candidates[keep]
            loss[keep] = y[keep]

    # Two distinct family winners per scramble, four independent covariance paths.
    starts = {}
    for run in SEEDS:
        order = sorted(CHARTS, key=lambda c: islands[run, c][1].min())
        for chart in order[:2]:
            pop, loss = islands[run, chart]
            starts[run, chart] = CMA(
                pop[loss.argmin()], sigma=0.012 if chart == "pocket" else 0.035
            )
    for generation in range(rounds):
        proposals = [
            Proposal(r, c, x)
            for (r, c), es in starts.items()
            for x in es.propose(rng[r])
        ]
        values = submit("C", generation, proposals)
        offset = 0
        for es in starts.values():
            es.update(values[offset : offset + es.size])
            offset += es.size
