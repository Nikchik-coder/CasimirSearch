"""Replay Phase 6 using only completed solves. Audit tensors and export the portable evidence."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import edge_check
import mechanism
import numpy as np
import optimize_box
import scaling
import yee_finalists
import yee_focus
import yee_orders
import yee_study
from enclosure_field import key_for, mesh
from pack_topology import attempts, table

from casimir_search.em.manybody import irreducible, orders
from casimir_search.em.observables import minimum_null_stress, null_stress

STUDIES = {
    "mechanism": mechanism,
    "scaling": scaling,
    "optimize_box": optimize_box,
    "edge_check": edge_check,
    "yee_study": yee_study,
    "yee_orders": yee_orders,
}


def read(path):
    return json.loads(path.read_text())


class Replay:
    def __init__(self, source, tmp):
        self.root = tmp
        self.cache = {}
        self.seen = set()
        for line in (source / "cache.jsonl").read_text().splitlines():
            for r in json.loads(line):
                if r["key"] in self.cache:
                    raise ValueError("Repeated cache key")
                self.cache[r["key"]] = r
                t = np.array(r["average"])
                np.testing.assert_allclose(
                    [r["mean"], r["min_mean_null"], r["axial_mean_null"], t[0, 0]],
                    [
                        t[0, 0],
                        minimum_null_stress(t),
                        null_stress(t),
                        np.trace(t[1:, 1:]),
                    ],
                    rtol=0,
                    atol=2e-12,
                )
                if (
                    r["pool"] > 24 * 1024**3
                    or not 0 <= r["sd"]
                    or not r["low"] - 1e-12 <= r["mean"] <= r["high"] + 1e-12
                ):
                    raise ValueError("Resource or tensor audit failed")

    def get(self, key, side):
        self.seen.add(key)
        r = self.cache[key]
        if (
            r["negative_magnitude"] + 1e-12 < max(0, -(side**3) * r["mean"])
            or not 0 <= r["negative_volume"] <= side**3 + 1e-12
        ):
            raise ValueError("Invalid negative integral")
        return r

    def measure(self, requests):
        results = []
        for case, rule, mask in requests:
            r = self.get(key_for(case, rule, mask), case.side)
            _, proof = mesh(case, rule, mask)
            for k, v in proof.items():
                if v is not None:
                    np.testing.assert_allclose(v, r[k], rtol=0, atol=1e-10)
            results.append(r)
        return results

    def batch(self, keys, todo, solve):
        if solve != yee_study.solve:
            raise ValueError("Expected volume replay")
        if todo:
            raise ValueError("Missing volume solve")
        # A complete cache makes the pending queue empty. Track every
        # requested key, including hits, and check its volume after replay.
        self.seen.update(keys)
        return [self.cache[k] for k in keys]


def subsets(rows, out):
    labels = ["z-", "z+", "x-", "x+", "y-", "y+"]
    detail = []
    aggregate = []
    for level in dict.fromkeys(
        r["level"] for r in rows if r["name"].startswith("mask-")
    ):
        tensors = {
            r["mask"]: r["average"]
            for r in rows
            if r["level"] == level and r["name"].startswith("mask-")
        }
        terms = irreducible(tensors, 6)
        grouped = orders(terms)
        np.testing.assert_allclose(grouped.sum(0), tensors[63], rtol=0, atol=1e-12)
        for mask, t in enumerate(terms[1:], start=1):
            names = " ".join(name for i, name in enumerate(labels) if mask & (1 << i))
            detail.append(
                {
                    "level": level,
                    "mask": mask,
                    "surfaces": names,
                    "order": mask.bit_count(),
                    "mean": t[0, 0],
                    "axial_mean_null": null_stress(t),
                }
            )
        for k, t in enumerate(grouped, start=1):
            aggregate.append(
                {
                    "level": level,
                    "order": k,
                    "mean": t[0, 0],
                    "axial_mean_null": null_stress(t),
                }
            )
    table(out / "subsets.csv", detail)
    table(out / "orders.csv", aggregate)


def frames(study):
    for row in study["records"]:
        design = study["designs"][row["name"]]
        t = np.array(row["average"])
        keys = (
            "name",
            "level",
            "key",
            "mean",
            "negative_magnitude",
            "negative_volume",
            "min_mean_null",
            "axial_mean_null",
            "local_min_null",
            "sd",
            "low",
            "high",
        )
        if "faces" in row:
            keys += ("mask", "cells", "area", "clearance", "gap", "faces")
            meta = {
                "family": design["family"],
                "count": row["mask"].bit_count(),
                "floor": design["floor"],
            }
        else:
            meta = {"edges": row["edges"], "grid": "x".join(map(str, row["shape"]))}
        yield {
            **{k: row[k] for k in keys},
            "side": design["side"],
            **meta,
            **{f"T{i}{j}": t[i, j] for i in range(1, 4) for j in range(i, 4)},
        }


def export(source, out):
    kind = (source / "parent").read_text().strip()
    study = read(source / "study.json")
    if int((source / "topology.exit").read_text()) or study["stage"] != "complete":
        raise ValueError("Incomplete run")
    with TemporaryDirectory() as tmp:
        lab = Replay(source, Path(tmp))
        if kind == "yee_focus":
            yee_focus.experiment(lab, source)
        elif kind == "yee_finalists":
            yee_finalists.experiment(lab, source)
        else:
            STUDIES[kind].experiment(lab)
        if read(lab.root / "study.json") != study or lab.seen != lab.cache.keys():
            raise ValueError("Replay divergence")
    for row in study["records"]:
        lab.get(row["key"], study["designs"][row["name"]]["side"])
    log = attempts(source)
    devices = [
        {"solves": len(tasks), "seconds": sum(r["seconds"] for r in tasks)}
        for tasks in [
            [r for r in lab.cache.values() if r["device"] == i] for i in range(2)
        ]
    ]
    stats = {
        "id": source.name,
        "script": kind,
        "rules": study["rules"],
        "calibration": read(source / "calibration.json"),
        "attempts": log,
        "devices": devices,
        "evaluations": len(lab.cache),
        "gpu_hours": sum(item["wall_seconds"] for item in log) / 1800,
        "evaluation_gpu_hours": sum(d["seconds"] for d in devices) / 3600,
        "requests": Counter(r["level"] for r in study["records"]),
    }
    if max(map(max, stats["calibration"].values())) > 2e-10:
        raise ValueError("Calibration mismatch")
    out.mkdir(parents=True)
    table(out / "scores.csv", list(frames(study)))
    for k, data in [("designs", study["designs"]), ("summary", stats)]:
        (out / f"{k}.json").write_text(
            json.dumps(data, allow_nan=False, indent=2) + "\n"
        )
    if "walls" in study:
        (out / "walls.json").write_text(json.dumps(study["walls"], indent=2) + "\n")
    if kind in ("mechanism", "yee_orders"):
        subsets(study["records"], out)
    print("Audited", stats["id"], stats["evaluations"], stats["gpu_hours"])


def closed(source, out):
    if int((source / "result.exit").read_text()):
        raise ValueError("Incomplete image sum")
    with (source / "closed.csv").open() as stream:
        values = list(csv.DictReader(stream))
    data = {(int(r["grid"]), int(r["order"])): float(r["mean"]) for r in values}
    for g in (6, 10, 14, 20, 30):
        if abs(data[g, 32] - data[g, 48]) > 1e-9:
            raise ValueError("Image quadrature failed")
    table(out / "closed.csv", values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--closed", type=Path)
    args = parser.parse_args()
    export(args.source, args.out)
    if args.closed:
        closed(args.closed, args.out)
