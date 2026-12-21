"""Persist complete generations and select unique primary leaders for refinement."""

import json

from pec_trial import FINE, MEDIUM, SCREEN, checkpoint
from population import CHARTS, SEEDS, run_campaign

from casimir_search.em.contacts import decode


def reconstruct(row):
    return decode(row["chart"], row["genes"])


def load_history(root):
    rows = []
    for path in sorted((root / "history").glob("*.json")):
        rows.extend(json.loads(path.read_text()))
    if len(rows) != 16106 or [r["index"] for r in rows] != list(range(16106)):
        raise ValueError("Incomplete history")
    return rows


def finalists(history):
    unique = {}
    for row in sorted(history, key=lambda r: r["mean"]):
        unique.setdefault(row["key"], row)
    leaders = [r for r in unique.values() if r["stage"] != "seed"][:50]
    extras = [r for r in history if r["label"] in ("flat", "dent-03")]
    for run in SEEDS:
        for c in CHARTS:
            extras.append(
                min(
                    (r for r in history if r["run"] == run and r["chart"] == c),
                    key=lambda r: r["mean"],
                )
            )
    extras.extend(
        (
            max(history, key=lambda r: r["negative_magnitude"]),
            min(history, key=lambda r: r["min_mean_null"]),
        )
    )
    return list({r["key"]: r for r in leaders + extras}.values())


def optimize(root, devices):
    directory = root / "history"
    directory.mkdir(exist_ok=True)
    count = 0
    batch = 0

    def submit(stage, generation, proposals):
        nonlocal count, batch
        path = directory / f"{batch:04}.json"
        batch += 1
        requests = [(p.chart, p.nets(), SCREEN) for p in proposals]
        results = devices.submit(requests)
        rows = [
            {
                **obs,
                "stage": stage,
                "run": p.run,
                "index": count + j,
                "generation": generation,
                "label": p.label,
                "chart": p.chart,
                "genes": p.genes.tolist(),
            }
            for j, (p, obs) in enumerate(zip(proposals, results, strict=True))
        ]
        if path.exists():
            if json.loads(path.read_text()) != rows:
                raise ValueError("Replay diverged from saved generation")
        else:
            checkpoint(path, rows)
        count += len(rows)
        best = min(rows, key=lambda r: r["mean"])
        print(
            stage,
            generation,
            count,
            best["index"],
            best["chart"],
            best["mean"],
            flush=True,
        )
        return [r["mean"] for r in rows]

    run_campaign(submit)
    history = load_history(root)
    chosen = finalists(history)
    for tag, rule in (("medium", MEDIUM), ("fine", FINE)):
        values = devices.submit([(r["chart"], reconstruct(r), rule) for r in chosen])
        for r, v in zip(chosen, values, strict=True):
            r[tag] = v
        checkpoint(root / "refined.json", chosen)
        print("D", tag, len(chosen), min(v["mean"] for v in values))
