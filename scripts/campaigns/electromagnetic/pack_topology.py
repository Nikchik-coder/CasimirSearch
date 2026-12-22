"""Audit the Phase 5 evidence and extract reproducible, portable tables."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from channel import validation
from resolution import validate_resolution
from topology import experiment
from topology_field import ALL_RULES, meshes, signature

from casimir_search.em.observables import minimum_null_stress, null_stress


class Replay:
    """Fail closed on any missing request. Never call a field solver."""

    def __init__(self, source, tmp):
        self.root = tmp
        self.cache = {}
        self.used = set()
        with (source / "cache.jsonl").open() as stream:
            for line in stream:
                for r in json.loads(line):
                    if r["key"] in self.cache:
                        raise ValueError("Duplicate cache record")
                    self.cache[r["key"]] = r

    def measure(self, requests):
        results = []
        for design, level, part in requests:
            key = signature(design, level, part)
            r = self.cache[key]
            self.used.add(key)
            t = np.asarray(r["average"])
            np.testing.assert_allclose(
                [r["mean"], r["min_mean_null"], r["axial_mean_null"]],
                [t[0, 0], minimum_null_stress(t), null_stress(t)],
                atol=2e-13,
                rtol=0,
            )
            if level == "target":
                _, proof = meshes(design, ALL_RULES[level])
                for name, value in proof.items():
                    np.testing.assert_allclose(value, r[name], rtol=0, atol=1e-12)
            if not (
                r["gap_bound"] >= 0.1 - 1e-12
                and r["clearance_bound"] >= 0.35 - 1e-12
                and abs(r["mesh_area"] - 18) < 0.05
                and r["pool"] <= 24 * 1024**3
            ):
                raise ValueError("Geometry or resource check failed")
            results.append(r)
        return results


def table(path, rows):
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def attempts(source):
    rows = []
    for p in sorted(source.glob("topology.*.manifest")):
        peak = [0, 0]
        with p.with_suffix(".memory.csv").open() as stream:
            for line in csv.reader(stream):
                if len(line) == 4:
                    i = int(line[1])
                    peak[i] = max(peak[i], int(line[2]))
        end = p.with_suffix(".exit")
        rev = p.read_text().splitlines()[0]
        rows.append(
            {
                "revision": rev,
                "wall_seconds": round(
                    end.stat().st_mtime - int(p.name.split(".")[1]), 2
                ),
                "exit": int(end.read_text()),
                "peak_MiB": peak,
            }
        )
    return rows


def contributions(rows):
    for r in rows:
        if "fine_0" not in r:
            continue
        for metric in ("mean", "axial_mean_null"):
            terms = [r["fine_" + str(i)][metric] for i in range(r["count"])]
            total = r["fine"][metric]
            yield {
                "id": r["id"],
                "observable": metric,
                **{
                    f"boundary_{i}": terms[i] if i < len(terms) else ""
                    for i in range(6)
                },
                "isolated_sum": sum(terms),
                "interaction": total - sum(terms),
                "full": total,
            }


def frames(rows):
    for r in rows:
        for name, value in r.items():
            if name.split("_")[0] not in ALL_RULES:
                continue
            t = np.array(value["average"])
            yield {
                "id": r["id"],
                "family": r["family"],
                "count": r["count"],
                "level": name,
                **{
                    k: value[k]
                    for k in (
                        "key",
                        "cells",
                        "faces",
                        "mesh_area",
                        "gap_bound",
                        "clearance_bound",
                        "mean",
                        "negative_magnitude",
                        "negative_volume",
                        "min_mean_null",
                        "axial_mean_null",
                        "local_min_null",
                    )
                },
                **{f"T{i}{j}": t[i, j] for i in range(1, 4) for j in range(i, 4)},
            }


def export(source, destination, channel, resolution=False):
    study = json.loads((source / "study.json").read_text())
    if study["stage"] != "complete" or int((source / "topology.exit").read_text()):
        raise ValueError("Incomplete campaign")
    with TemporaryDirectory() as tmp:
        lab = Replay(source, Path(tmp))
        if resolution:
            validate_resolution(lab, source)
        else:
            (validation if channel else experiment)(lab)
        if (
            lab.used != lab.cache.keys()
            or json.loads((lab.root / "study.json").read_text()) != study
        ):
            raise ValueError("Replay divergence")
    attempts_log = attempts(source)
    devices = [
        {"solves": len(tasks), "seconds": sum(r["seconds"] for r in tasks)}
        for tasks in [
            [r for r in lab.cache.values() if r["device"] == i] for i in range(2)
        ]
    ]
    rows = study["records"]
    observations = list(frames(rows))
    total = sum(item["wall_seconds"] for item in attempts_log)
    calibration = json.loads((source / "calibration.json").read_text())
    if max(map(max, calibration.values())) > 2e-11:
        raise ValueError("Calibration mismatch")
    stats = {
        "rules": study["rules"],
        "controls": sum("genes" not in r for r in rows),
        "attempts": attempts_log,
        "calibration": calibration,
        "devices": devices,
        "evaluations": len(lab.cache),
        "gpu_hours": 2 * total / 3600,
        "evaluation_gpu_hours": sum(d["seconds"] for d in devices) / 3600,
        "requests": Counter(r["level"] for r in observations),
    }
    print(json.dumps(stats))
    destination.mkdir(parents=True)
    table(destination / "scores.csv", observations)
    if not resolution:
        table(destination / "contributions.csv", list(contributions(rows)))
    layouts = [
        {k: v for k, v in r.items() if k.split("_")[0] not in ALL_RULES} for r in rows
    ]
    data = {"summary": stats, "layouts": layouts}
    if not channel and not resolution:
        data["archives"] = study["archives"]
    for key, payload in data.items():
        (destination / f"{key}.json").write_text(
            json.dumps(payload, allow_nan=False, indent=2) + "\n"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--channel", action="store_true")
    mode.add_argument("--resolution", action="store_true")
    args = parser.parse_args()
    export(args.source, args.out, args.channel, args.resolution)
