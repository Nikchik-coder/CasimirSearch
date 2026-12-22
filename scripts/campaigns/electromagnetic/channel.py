"""Fixed tests after the wall signal in topology-01. Share the original deadline."""

import argparse
from dataclasses import asdict
from pathlib import Path

import numpy as np
from pec_trial import checkpoint
from topology import by_score, distinct, entry, measure
from topology_field import RULES, Lab, calibration

from casimir_search.em.layouts import Layout


def sweep():
    out = {}

    def add(name, n=4, gap=0.12, length=2.6, x=0.5):
        out[name] = entry(name, Layout("channel", n, (gap, length, x)))

    for n in (4, 5, 6):
        for g in (0.1, 0.12, 0.15, 0.2, 0.25, 0.30):
            add(f"walls-{n}-{g}", n, g)
    for x in (0.55, 0.65, 0.8, 1.0, 1.3, 1.6):
        add(f"out-{x}", x=x)
    # Horizontal distance alone guarantees the strict unit gap to either rim.
    add("strict", x=float(1 + np.sqrt((18 - 2 * 0.76 * 2.6) / 2) / 2))
    for length in (1.0, 1.5, 2.0, 2.4, 2.8, 3.0):
        add(f"span-{length}", length=length)
    for w in (0.3, 0.42, 0.55, 0.72):
        for d in (0.034, 0.075, 0.115, 0.18, 0.27):
            key = f"paired-{w}-{d}"
            out[key] = entry(
                key, Layout("dish", 2, (d, w, 2.0, 0.5, 0.0, 2.0, 0.5, 0.5))
            )
    return out


def validation(lab):
    cases = sweep()
    rows = list(cases.values())

    def save(stage):
        checkpoint(
            lab.root / "study.json",
            {
                "stage": stage,
                "records": rows,
                "rules": {k: asdict(v) for k, v in RULES.items()},
            },
        )
        print("Checkpoint", stage, len(rows), len(lab.cache), flush=True)

    for level in ("screen", "fine"):
        measure(lab, rows, level)
        save(level)
    multi = [r for r in rows if r["count"] > 2]
    two = [r for r in rows if r["count"] == 2]
    winners = distinct(
        by_score(multi, "mean", "fine")[:1],
        by_score(multi, "min_mean_null", "fine")[:1],
        by_score(two, "mean", "fine")[:1],
    )
    chosen = distinct(
        winners,
        [cases[k] for k in ("strict", "walls-4-0.12", "walls-5-0.12", "walls-6-0.12")],
    )
    for level in ("adaptive", "alternate", "flux"):
        measure(lab, chosen, level)
        save(level)
    # Resolve isolated + interaction terms using matched grids for each body.
    for part in range(6):
        group = [r for r in chosen if part < r["count"]]
        measure(lab, group, "fine", part)
    save("isolated")
    measure(lab, chosen, "target")
    save("complete")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    with Lab(args.root) as lab:
        calibration(lab)
        validation(lab)
