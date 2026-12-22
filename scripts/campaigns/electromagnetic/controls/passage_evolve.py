"""Deterministic differential evolution with a different loss per island."""

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from casimir_search.em.bore import experiment


def design(u):
    # Fixed 40 nm clear radius at both ends. Continuous periodic cubic.
    a, b, c, d, e = u
    return "_".join(map(str, [40, a, b, c, d, e, 40]))


def task(item):
    dest, i, u, q = item
    row, data = experiment(design(u), 80, q)
    np.save(dest / f"{i}.npy", data)
    return dict(id=i, **row)


def campaign(dest):
    rng = np.random.default_rng(413)
    low = np.array([40, 65, 85, 65, 40])
    high = np.array([160, 182, 185, 182, 160])
    pop = rng.integers(low, high + 1, size=(4, 10, 5))
    pop[:, 0] = [114, 156, 168, 156, 114]
    pop[:, 1] = [62, 133, 145, 133, 62]
    loss = np.full((4, 10), np.inf)
    state = {}
    with ProcessPoolExecutor(12) as pool, (dest / "scan.csv").open("w") as out:

        def evaluate(points, q, step):
            todo = list(
                dict.fromkeys(
                    (tuple(p), q) for p in points if (tuple(p), q) not in state
                )
            )
            jobs = [(dest, i, u, q) for i, (u, q) in enumerate(todo, len(state))]
            for key, row in zip(todo, pool.map(task, jobs), strict=True):
                state[key] = row
                writer = csv.DictWriter(out, ["step", *row], lineterminator="\n")
                if len(state) == 1:
                    writer.writeheader()
                writer.writerow(dict(step=step, **row))
            out.flush()
            return np.array([objective(state[(tuple(u), q)]) for u in points])

        for step in range(10):
            trial = pop.copy()
            if step:
                for i in range(4):
                    for j in range(10):
                        a, b, c = rng.choice(
                            np.delete(np.arange(10), j), 3, replace=False
                        )
                        mutant = pop[i, a] + rng.uniform(0.4, 0.96) * (
                            pop[i, b] - pop[i, c]
                        )
                        trial[i, j] = np.clip(
                            np.where(rng.random(5) < 0.76, mutant, pop[i, j]).round(),
                            low,
                            high,
                        )
            values = evaluate(trial.reshape(-1, 5), 0, step).reshape(4, 10, 4)
            for i in range(4):
                better = values[i, :, i] < loss[i]
                pop[i, better] = trial[i, better]
                loss[i, better] = values[i, better, i]
            print(step, len(state), loss.min(1))
        points = np.array([u for u, q in state])
        for q, number in [(1, 12), (2, 5)]:
            v = evaluate(points, q - 1, 10)
            points = points[np.unique(v.argsort(0)[:number])]
            evaluate(points, q, 10 + q)
        print("completed", len(state))


def objective(row):
    return [row["local"], row["window"], -row["negative"], -row["longest"]]


if __name__ == "__main__":
    campaign(Path(sys.argv[1]))
