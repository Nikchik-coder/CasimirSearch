"""Separate mesh, frequency and spatial changes for the paired Phase 5 leaders."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from pec_trial import checkpoint
from topology import by_score, distinct, entry, layout_of, measure
from topology_field import RECHECK, Lab, calibration


def load_parent(root):
    parent = root.parent / (root / "parent").read_text().strip()
    if parent.parent != root.parent or int((parent / "topology.exit").read_text()):
        raise ValueError("Invalid parent")
    study = json.loads((parent / "study.json").read_text())
    if study["stage"] != "complete":
        raise ValueError("Parent incomplete")
    return parent, study["records"]


def selected(root):
    channel, controls = load_parent(root)
    _, proposals = load_parent(channel)
    # Choose only layouts checked on the primary target rule.
    two = [r for r in controls if r["count"] == 2]
    choices = distinct(
        by_score(controls, "mean", "target", True)[:1],
        by_score(two, "mean", "target")[:1],
        by_score(proposals, "mean", "target")[:1],
        by_score(proposals, "min_mean_null", "target")[:1],
    )
    return [entry(r["id"], layout_of(r)) for r in choices]


def validate_resolution(lab, source):
    rows = selected(source)
    for name in RECHECK:
        measure(lab, rows, name)
        checkpoint(
            lab.root / "study.json",
            {
                "stage": "complete" if name == next(reversed(RECHECK)) else name,
                "records": rows,
                "rules": {k: asdict(v) for k, v in RECHECK.items()},
            },
        )
        print("Checkpoint", name, len(rows), len(lab.cache), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    with Lab(args.root) as lab:
        calibration(lab)
        validate_resolution(lab, args.root)
