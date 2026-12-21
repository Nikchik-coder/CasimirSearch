"""Run deterministic search stages only after the asymmetric screen passes."""

import argparse
import json
from pathlib import Path

import numpy as np
from pec_trial import FINE, SCREEN, Devices, checkpoint

from casimir_search.em.contacts import holdout
from casimir_search.em.ranking import OBJECTIVES, compare_ranks


def audit(rows):
    report = {}
    for metric, sign in OBJECTIVES.items():
        a, b = [
            sign * np.array([r[level][metric] for r in rows])
            for level in ("screen", "fine")
        ]
        result = compare_ranks(a, b)
        top = b.argsort()[:5]
        scale = max(abs(b.min()), 1e-15)
        result["top5_scaled_error"] = float(abs(a[top] - b[top]).max() / scale)
        result["regret"] = float((b[a.argmin()] - b.min()) / scale)
        report[metric] = result
    m = report["mean"]
    report["pass"] = bool(
        len(rows) == 32
        and (m["spearman"] or 0) >= 0.98
        and m["top_overlap"] >= 4
        and m["regret"] < 0.002
        and m["top5_scaled_error"] < 0.02
    )
    return report


def validate(root, devices):
    cases = list(holdout())
    rows = [{"chart": c, "nets": h.tolist()} for c, h in cases]
    for label, rule in (("screen", SCREEN), ("fine", FINE)):
        data = devices.submit([(c, h, rule) for c, h in cases])
        for row, info in zip(rows, data, strict=True):
            row[label] = info
        checkpoint(root / "validation.json", rows)
    report = audit(rows)
    print(json.dumps(report, indent=2))
    checkpoint(root / "gate.json", report)
    if not report["pass"]:
        raise RuntimeError("Holdout failed. Do not start evolution.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("stage", choices=["validate", "search", "verify"])
    args = p.parse_args()
    with Devices(args.root) as devices:
        errors = devices.calibrate(*next(holdout()))
        checkpoint(args.root / (args.stage + "-calibration.json"), errors)
        if args.stage == "validate":
            validate(args.root, devices)
        elif args.stage == "verify":
            from verify_stage import verify

            verify(args.root, devices)
        else:
            from search_stage import optimize

            if not audit(json.loads((args.root / "validation.json").read_text()))[
                "pass"
            ]:
                raise RuntimeError("Gate has not passed")
            optimize(args.root, devices)
