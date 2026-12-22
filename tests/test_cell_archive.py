"""Replay all cell scores and the main physical comparisons without CUDA."""

import csv
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.accessible import stress_scores
from casimir_search.em.devices import project

ROOT = Path(__file__).resolve().parents[1] / "results" / "electromagnetic" / "cells-01"


def read(name, **filters):
    with (ROOT / (name + ".csv")).open() as stream:
        return [
            r
            for r in csv.DictReader(stream)
            if all(r[k] == str(v) for k, v in filters.items())
        ]


class Archive(unittest.TestCase):
    def test_scaling(self):
        for test, alpha in [("A", 1), ("B", 4 / 3)]:
            rows = read("scaling", test=test, q=1)
            self.assertEqual(len(rows), 10)
            for x in rows:
                n = int(x["N"])
                for key in ["negative_J", "null_J"]:
                    self.assertAlmostEqual(
                        float(x[key]) / float(rows[0][key]) / n**alpha, 1.0, 10
                    )
        for row in read("sharing"):
            self.assertLess(float(row["saving"]), 0.5)
            if row["name"] == "simple":
                dims = [int(x) for x in row["shape"].split("x")]
                self.assertAlmostEqual(
                    float(row["area"]),
                    int(row["N"]) * (3 + sum(1 / d for d in dims)),
                    delta=1e-5,
                )

    def test_scores(self):
        with np.load(ROOT / "fields.npz") as f:
            seen = set()
            for row in read("fields"):
                key = row["run"] + "_" + row["key"]
                seen.add(key)
                a = f[key + "_" + row["mask"]]
                s = stress_scores(a[:, 4:].reshape(-1, 4, 4), a[:, 3])
                for name in (
                    "mean",
                    "positive",
                    "negative",
                    "volume",
                    "occupied",
                    "pressure0",
                    "z_mean",
                ):
                    np.testing.assert_allclose(s[name], float(row[name]), atol=1.0e-10)
            self.assertEqual(len(seen), 158)
            rows = read("channels", stage=1, run="cellular-02")
            self.assertEqual(len(rows), 13)
            for r in rows:
                if r["name"] == "sealed":
                    continue
                a = f["cellular-02_" + r["key"] + "_ray"]
                self.assertAlmostEqual(float(r["path"]), a[:, 3] @ (a[:, 4] + a[:, 9]))
                self.assertAlmostEqual(
                    float(r["delta_E"]),
                    0.027 * int(r["N"]) * (float(r["mean"]) - float(r["sealed"])),
                )
                self.assertGreater(float(r["delta"]), 0)
                self.assertGreater(float(r["delta_least"]), 0)
        for name in ["volume", "outer", "area", "metal", "clearance"]:
            key = {"outer": "outer_span", "metal": "wall_volume", "volume": "void"}.get(
                name, name
            )
            rows = read("protocols", protocol=name)
            self.assertLess(np.ptp([float(r[key]) for r in rows]), 1.0e-9)

    def test_warm_cell(self):
        rows = read("radial_check")
        self.assertEqual(len(rows), 378)
        self.assertLess(max(abs(float(r["residual"])) for r in rows), 3.0e-10)
        for r in read("exterior", q=1):
            [match] = read(
                "radial_check", model=r["model"], t=r["t"], nm=r["nm"], r=r["r"]
            )
            self.assertAlmostEqual(float(match["volume"]), float(r["mean"]), 8)
            self.assertLessEqual(float(r["low"]), float(r["isolated"]) + 1.0e-13)
            self.assertGreaterEqual(float(r["high"]), float(r["isolated"]) - 1.0e-13)
        for row in read("devices", lattice="fcc", T=300):
            [z] = read(
                "voids", nm=row["nm"], t=row["t"], model=row["model"], q=1, T=300
            )
            s = project(
                {k: v if k == "model" else float(v) for k, v in z.items()},
                "fcc",
                float(row["side_m"]),
            )
            self.assertEqual(int(row["N"]), s["N"])
            for name in ("negative_J", "device_J_m3", "metal_kg", "field_kg"):
                self.assertAlmostEqual(float(row[name]) / s[name], 1)
            self.assertGreater(s["metal_kg"], 1.0e20 * abs(s["field_kg"]))

    def test_stack_check(self):
        rows = read("stack_check", eta="1e-05")
        self.assertEqual(len(rows), 6)
        for row in rows:
            self.assertLess(abs(float(row["b"]) / float(row["table"]) - 1), 1.0e-5)
        for row in read("periodic", T=300, q=1):
            if row["model"] != "PEC":
                self.assertGreater(float(row["mean"]), 0)
        for m in ["voids", "periodic", "nitride"]:
            for a, b in zip(read(m, q=0), read(m, q=1), strict=True):
                self.assertLess(abs(float(a["mean"]) - float(b["mean"])), 3.0e-8)

    def test_irregular_coverage(self):
        old = read("irregular")
        self.assertEqual(len(old), 24)
        patched = {(r["name"], r["n"], r["angle"]): r for r in read("witness")}
        self.assertEqual(len(patched), 12)
        for row in old:
            if row["faces"] == row["hit"]:
                continue
            new = patched[(row["name"], row["n"], row["angle"])]
            self.assertEqual(new["faces"], new["hit"])
            self.assertEqual(int(new["extra"]) + int(row["hit"]), int(new["hit"]))
            self.assertLess(abs(float(row["mean"]) - float(new["mean"])), 0.002)
