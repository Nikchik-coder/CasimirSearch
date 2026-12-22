"""Adaptive geometry re-search on the independent surface formulation."""

import json
import sys
from pathlib import Path

import numpy as np
import pec_trial
from passage_gpu import calibrate, check, run

from casimir_search.em.bore import shape

OBJECTIVES = [("local", 1), ("negative", -1), ("longest", -1), ("window", 1)]


def campaign(lab):
    rng = np.random.default_rng(814)

    def stage(names, q, material="Al", T=0):
        names = list(names)
        jobs = {
            s + "_" + str(q) + "_" + material + "_" + str(T): (s, 80, q, material, T)
            for s in names
        }
        todo = {k: (lab.root, k, *p) for k, p in jobs.items() if k not in lab.cache}
        return lab.batch(list(jobs), todo, run)

    def order(rows, n):
        return list(
            dict.fromkeys(
                r["name"]
                for key, sign in OBJECTIVES
                for r in sorted(rows, key=lambda a: sign * a[key])[:n]
            )
        )

    prev = lab.root.parent / "passage-surface-01" / "cache.jsonl"
    initial = order(
        [
            r
            for l in prev.read_text().splitlines()
            for r in json.loads(l)
            if r["q"] == 2 and r["metal"] == "Al" and not r["T"] and "_" in r["name"]
        ],
        4,
    )
    lo = np.array([40, 65, 85, 65, 40])
    hi = np.array([155, 181, 185, 181, 155])
    pop = rng.integers(lo, hi + 1, size=(4, 12, 5))
    for j, s in enumerate(initial[:10]):
        pop[:, j] = list(map(int, s.split("_")[1:-1]))
    best = np.full((4, 12), np.inf)
    for step in range(16):
        trial = pop.copy()
        for i in range(4):
            for j in range(12):
                if step:
                    a, b, c = rng.choice(np.delete(np.arange(12), j), 3, replace=False)
                    base = pop[i, a] if step < 8 else pop[i, best[i].argmin()]
                    v = (
                        base
                        + rng.uniform(0.28, 0.92) * (pop[i, b] - pop[i, c])
                        + rng.normal(0, 2, 5)
                    )
                    trial[i, j] = np.clip(
                        np.where(rng.random(5) < 0.8, v, pop[i, j]).round(), lo, hi
                    )

                def label(u):
                    return "_".join(map(str, [40, *u, 40]))

                while (
                    shape(label(trial[i, j]), 80, np.linspace(-184.5, 184.5, 301))[
                        0
                    ].max()
                    > 196
                ):
                    trial[i, j] = (trial[i, j] * 0.96).astype(int).clip(lo, hi)
        names = [label(u) for u in trial.reshape(-1, 5)]
        scores = {r["name"]: r for r in stage(names, 0)}
        for i, (k, sign) in enumerate(OBJECTIVES):
            v = sign * np.array([scores[s][k] for s in names[i * 12 : i * 12 + 12]])
            mask = v < best[i]
            best[i, mask] = v[mask]
            pop[i, mask] = trial[i, mask]
        print("generation", step, len(lab.cache), best.min(1), flush=True)
    data = list(lab.cache.values())
    for q, n in [(1, 15), (2, 6), (3, 3), (4, 1)]:
        data = stage(order(data, n) + ["sphere"], q)
    elite = order(data, 1)
    if "sphere" not in elite:
        elite.append("sphere")
    (lab.root / "names.json").write_text(json.dumps(elite))
    for m, T in [("Ag", 0), ("Au", 0), ("PEC", 0), ("Al", 4), ("Al", 77), ("Al", 300)]:
        stage(elite, 3, m, T)
    print("Finished", len(lab.cache), elite, flush=True)


if __name__ == "__main__":
    with pec_trial.Devices(Path(sys.argv[1])) as lab:
        ref = calibrate()
        checks = [w.submit(check, ref) for w in lab.workers]
        print("Calibration", ref, [x.result() for x in checks], flush=True)
        campaign(lab)
