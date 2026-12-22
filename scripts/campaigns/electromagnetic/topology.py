"""Two independent multi-body searches and a paired symmetry experiment."""

import argparse
from dataclasses import asdict
from pathlib import Path

import numpy as np
from pec_trial import checkpoint
from topology_designs import (
    CAMPAIGNS,
    controls,
    decode,
    descriptor,
    initial,
    mutate,
    proposals,
)
from topology_field import RULES, Lab, calibration

from casimir_search.elites import Elites
from casimir_search.em.layouts import Layout

GENERATIONS = 8
SPLITS = ("flat", "p4", "spline-50", "reference", "split-50", "offset-0", "offset-50")


def entry(key, layout, **meta):
    return dict(id=key, **asdict(layout), **meta)


def layout_of(row):
    return Layout(row["family"], row["count"], tuple(row["params"]), row["nets"])


def measure(lab, rows, label, part=None):
    results = lab.measure([(layout_of(r), label, part) for r in rows])
    name = label if part is None else label + f"_{part}"
    for record, result in zip(rows, results, strict=True):
        record[name] = result


def by_score(rows, metric, level, multi=False):
    return sorted(
        (r for r in rows if level in r and (not multi or r["count"] > 2)),
        key=lambda r: r[level][metric],
    )


def distinct(*groups):
    return list({r["id"]: r for group in groups for r in group}.values())


class Campaign:
    def __init__(self, name):
        self.name = name
        self.metric, seed = CAMPAIGNS[name]
        self.rng = np.random.default_rng(seed)
        self.archive = Elites()
        self.rows = {}

    def generation(self, index):
        if not index:
            batch = list(initial(self.rng))
        else:
            batch = list(proposals(self.archive, self.rows, self.rng))
            # Exploit in parallel with uniform niche sampling. Keep the two-
            # and multi-body branches active even if one dominates globally.
            for i in range(8):
                multi = i % 2 == 1
                level = "adaptive" if index >= 2 and i < 4 else "screen"
                ranked = by_score(self.rows.values(), self.metric, level, multi)
                if ranked:
                    batch[i] = mutate(ranked[0], self.rng, change=i >= 6)
        result = []
        for family, n, x, parent in batch:
            design = decode(family, n, x)
            key = f"{self.name}{len(self.rows):03d}"
            r = entry(
                key,
                design,
                genes=x.tolist(),
                generation=index,
                parent=parent,
                cell=descriptor(design),
            )
            self.rows[key] = r
            result.append(r)
        return result

    def promote(self):
        rows = list(self.rows.values())
        fresh = [r for r in rows if "adaptive" not in r]
        leaders = by_score(fresh, self.metric, "screen")
        many = by_score(fresh, self.metric, "screen", True)
        unique = {}
        for row in leaders:
            unique.setdefault(row["family"], row)
        promoted = distinct([r for r in leaders if r["count"] == 2][:2], many[:2])
        represented = {r["family"] for r in promoted}
        others = [r for family, r in unique.items() if family not in represented]
        return distinct(
            promoted,
            sorted(
                others,
                key=lambda r: sum(
                    "adaptive" in old and old["family"] == r["family"] for old in rows
                ),
            )[:2],
        )

    def summary(self):
        a = self.archive
        return {
            "metric": self.metric,
            "seed": CAMPAIGNS[self.name][1],
            "discrepancy": a.spread,
            "cells": [
                {"cell": c, "elite": a.elite(c), "retained": a.contenders(c)}
                for c in a.cells
            ],
        }

    def shortlist(self):
        fine = by_score(self.rows.values(), self.metric, "adaptive")
        # Carry forward the leading refined two-body and multi-body candidates
        # and a challenger selected independently by the coarse screen.
        return distinct(
            [r for r in fine if r["count"] == 2][:2],
            [r for r in fine if r["count"] > 2][:3],
            by_score(self.rows.values(), self.metric, "screen")[:1],
        )


def experiment(lab):
    fixed = {k: entry(k, v) for k, v in controls().items()}
    designs = list(fixed.values())

    def save(stage):
        checkpoint(
            lab.root / "study.json",
            {
                "stage": stage,
                "records": designs,
                "archives": [c.summary() for c in campaigns],
                "rules": {k: asdict(v) for k, v in RULES.items()},
            },
        )
        print("Checkpoint", stage, len(designs), len(lab.cache), flush=True)

    campaigns = [Campaign(name) for name in CAMPAIGNS]
    measure(lab, designs, "screen")
    for a, b in (
        ("p4", "mirror"),
        ("spline-25", "spline-75"),
        ("reference", "split-100"),
    ):
        for metric, _ in CAMPAIGNS.values():
            if abs(fixed[a]["screen"][metric] - fixed[b]["screen"][metric]) > 2e-10:
                raise RuntimeError("Reflection check failed")
    save("controls")
    for gen in range(GENERATIONS):
        batches = [c.generation(gen) for c in campaigns]
        current = [r for batch in batches for r in batch]
        measure(lab, current, "screen")
        designs.extend(current)
        for c, batch in zip(campaigns, batches, strict=True):
            for r in batch:
                c.archive.add(r["cell"], r["id"], r["screen"][c.metric])
        if gen % 2:
            groups = [c.promote() for c in campaigns]
            measure(lab, [r for group in groups for r in group], "adaptive")
            for c, group in zip(campaigns, groups, strict=True):
                for r in group:
                    c.archive.refine(r["cell"], r["id"], r["adaptive"][c.metric])
        save(f"generation-{gen}")
    selected = distinct(fixed.values(), *(c.shortlist() for c in campaigns))
    measure(lab, selected, "fine")
    save("fine")
    comparisons = [fixed[k] for k in SPLITS]
    for part in (0, 1):
        # The same mesh and probes as the coupled run. Fixed z null direction
        # is additive. Eigenvalue minimization does not commute with subtraction.
        measure(lab, comparisons, "fine", part)
    save("isolated")
    finalists = [fixed["flat"], fixed["p4"]]
    for metric, _ in CAMPAIGNS.values():
        ranked = by_score(selected, metric, "fine")
        finalists = distinct(
            finalists,
            [r for r in ranked if r["count"] == 2][:1],
            [r for r in ranked if r["count"] > 2][:1],
        )
    for level in ("alternate", "flux", "target"):
        measure(lab, finalists, level)
        save(level)
    save("complete")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    with Lab(args.root) as lab:
        calibration(lab)
        experiment(lab)
