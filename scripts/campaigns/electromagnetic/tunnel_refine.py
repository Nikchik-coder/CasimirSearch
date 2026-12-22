"""Re-rank unresolved mouths. Penalize steep lips via the design domain."""

import json
import sys
from pathlib import Path

import numpy as np
from tunnel_gpu import calibrate, check, pec_trial, run


def fitness(r):
    # Require real interior area and avoid a lobe cut by the end plane.
    if (
        r["amount"] < 10
        or r["hi"] >= 20 * r["scale"] - 1
        or r["lo"] <= -20 * r["scale"] + 1
        or r["local"] >= 0
    ):
        return 1e6 - min(100, r["amount"])
    return r["ratio"]


def campaign(lab):
    def stage(pairs, q, metal="Al", T=0, grade=False):
        params = [(*p, q, metal, T, grade) for p in pairs]
        jobs = {"-".join(map(str, p)): p for p in params}
        needed = {k: (lab.root, k, *p) for k, p in jobs.items() if k not in lab.cache}
        return lab.batch(list(jobs), needed, run)

    def ranked(rows, n):
        return [(r["name"], r["scale"]) for r in sorted(rows, key=fitness)[:n]]

    source = lab.root.parent / "tunnel-search-01"
    rows = [
        r
        for l in (source / "cache.jsonl").read_text().splitlines()
        for r in json.loads(l)
    ]
    suspects = [r for r in rows if r["q"] == 0 and r["complete"] < 0]
    pairs = [
        (r["name"], r["scale"])
        for r in sorted(suspects, key=lambda r: r["complete"])[:6]
    ]
    for q in (1, 2, 3):
        stage(pairs, q)
    stage(ranked([r for r in rows if r["q"] == 0 and "_" in r["name"]], 50), 1)
    rng = np.random.default_rng(1409)
    for metal in ["Al", "PEC"]:
        pop = rng.integers(40, 197, size=(18, 7))
        pop[:, 6] = rng.integers(55, 132, size=18)
        pop[0] = [120, 154, 170, 155, 122, 60, 90]
        pop[1] = [142, 196, 160, 82, 40, 40, 95]
        best = np.full(18, 1e9)
        for it in range(18):
            trial = pop.copy()
            group = []
            for j in range(len(pop)):
                if it:
                    a, b, c = rng.choice(np.delete(np.arange(18), j), 3, replace=False)
                    base = pop[a if it < 10 else best.argmin()]
                    v = (
                        base
                        + rng.uniform(0.25, 0.91) * (pop[b] - pop[c])
                        + rng.normal(0, 2, 7)
                    )
                    trial[j] = np.clip(
                        np.where(rng.random(7) < 0.8, v, pop[j]).round(),
                        [40] * 6 + [55],
                        [196] * 6 + [158],
                    )
                u = trial[j]
                u[0] = min(u[0], 40 + u[6])
                u[4] = np.clip(u[4], u[5] - u[6], u[5] + u[6])
                group.append(("_".join(map(str, [40, *u[:6]])), float(u[6] / 10)))
            costs = {
                (r["name"], r["scale"]): fitness(r) for r in stage(group, 1, metal)
            }
            val = np.array([costs[p] for p in group])
            sel = val < best
            best[sel] = val[sel]
            pop[sel] = trial[sel]
            print("generation", metal, it, len(lab.cache), best.min(), flush=True)
        pool = [r for r in lab.cache.values() if r["q"] == 1 and r["metal"] == metal]
        fine = stage(ranked(pool, 18), 2, metal)
        finest = stage(ranked(fine, 6), 3, metal)
        elite = ranked(finest, 3)
        (lab.root / (metal + ".json")).write_text(json.dumps(elite))
        if metal == "Al":
            for T in (4, 77, 300):
                stage(elite, 3, "Al", T)
        print(metal, elite, flush=True)
    for q in (2, 3):
        stage(
            [
                (name, k)
                for k in (2, 4, 8, 16, 32, 64, 128, 256)
                for name in ("cosine", "flare", "drift", "spline", "waves")
            ],
            q,
            "PEC",
            0,
            True,
        )
        stage([("straight", k) for k in (8, 16, 32, 64)], q, "PEC", 0, True)
    print("Finished", len(lab.cache), flush=True)


if __name__ == "__main__":
    with pec_trial.Devices(Path(sys.argv[1])) as lab:
        ref = calibrate()
        checks = [w.submit(check, ref) for w in lab.workers]
        print("Calibration", ref, [x.result() for x in checks], flush=True)
        campaign(lab)
