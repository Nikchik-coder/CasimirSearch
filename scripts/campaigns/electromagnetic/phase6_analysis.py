"""Generate paired sensitivity tables exclusively from archived field tensors."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np


def read(folder, file="scores.csv"):
    with (folder / file).open() as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def groups(path):
    out = defaultdict(dict)
    for r in read(path):
        out[r["name"]][r["level"]] = r
    return out


def envelope(rules, metric, base=None):
    levels = sorted(rules if base is None else rules.keys() & base.keys())
    if not levels:
        raise ValueError("Need matched rules")
    values = [
        float(rules[k][metric]) - (float(base[k][metric]) if base else 0.0)
        for k in levels
    ]
    return {
        "min": min(values),
        "max": max(values),
        "spread": float(np.ptp(values)),
        "levels": " ".join(levels),
    }


def analyze(root):
    # All refinements are paired within a calculation method. Unrelated
    # meshes from different methods are never subtracted as if matched.
    bounds = []
    for run in (
        root,
        root / "scaling",
        root / "box",
        root / "edges",
        root / "volume",
        root / "orders",
        root / "finalists",
        root / "focus",
    ):
        designs = groups(run)
        for name, levels in designs.items():
            settings = levels
            base = ""
            if run.name == "box":
                if "target" not in levels:
                    continue
                settings = {k: levels[k] for k in ("fine", "edge", "target")}
                base = f"A{name[1]}-0-00"
            elif run.name == "scaling":
                base = "nested-6-" + name.split("-")[-1]
            elif run.name == "edges" and name.startswith("nested-"):
                base = "nested-6"
            elif name.startswith("gap-"):
                base = "gap-0.1"
            elif name.startswith("fixed-"):
                base = "fixed-0.1"
            elif (
                run.name == "finalists"
                and name != "nested-2"
                and (name.startswith("nested") or name[1] == "0")
            ):
                base = "A0-0-00"
            for metric in ("mean", "min_mean_null", "negative_magnitude", "sd"):
                info = {"source": run.name, "name": name, "metric": metric}
                bounds.append({**info, "subtract": "", **envelope(settings, metric)})
                if base and base != name:
                    bounds.append(
                        {
                            **info,
                            "subtract": base,
                            **envelope(settings, metric, designs[base]),
                        }
                    )
    write(root / "sensitivity.csv", bounds)
    body = []
    for folder in (root, root / "orders"):
        data = defaultdict(dict)
        for r in read(folder, "orders.csv"):
            data[r["level"]][int(r["order"])] = r
        for label, terms in data.items():
            for metric in ("mean", "axial_mean_null"):
                q = np.array([float(terms[i][metric]) for i in range(1, 7)])
                body.append(
                    {
                        "source": folder.name,
                        "level": label,
                        "metric": metric,
                        "isolated": q[0],
                        "pairs": q[1],
                        "through_two": q[:2].sum(),
                        "higher": q[2:].sum(),
                        "all": q.sum(),
                        "fraction_of_pair_cancelled": -q[2:].sum() / q[1],
                    }
                )
    write(root / "balance.csv", body)
    targets = []
    for name, levels in sorted(groups(root / "box").items()):
        if "target" not in levels:
            continue
        r = levels["target"]
        row = {
            k: r[k]
            for k in (
                "name",
                "side",
                "mean",
                "negative_magnitude",
                "negative_volume",
                "min_mean_null",
                "low",
                "high",
                "sd",
            )
        }
        row["relative_sd"] = float(r["sd"]) / abs(float(r["mean"]))
        targets.append(row)
    write(root / "targets.csv", targets)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    analyze(parser.parse_args().root)
