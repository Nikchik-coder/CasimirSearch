"""Recheck sign accounting, doublet uncertainty and the periodic limit."""

import csv
import json
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.bore import scores
from casimir_search.em.passage import bath

ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/passages-01"


def read(tag, **keys):
    with (ROOT / (tag + ".csv")).open() as f:
        return [
            r for r in csv.DictReader(f) if all(r[k] == str(v) for k, v in keys.items())
        ]


class TestArchive(unittest.TestCase):
    def test_accounting(self):
        for key in ["surface", "check", "scan", "chains", "refine", "evolve"]:
            for r in read(key):
                self.assertAlmostEqual(
                    float(r["positive"]) - float(r["negative"]), float(r["complete"])
                )
                self.assertAlmostEqual(
                    sum(float(r[k]) for k in ("path", "left", "right")),
                    float(r["complete"]),
                )
                self.assertGreater(float(r["complete"]), 0.0)
                if "T" in r:
                    shift = 369 * int(r.get("N", 1)) * 4 * bath(float(r["T"])) / 3
                    self.assertAlmostEqual(
                        float(r["physical"]) - float(r["path"]), shift
                    )
        for r in read("tails"):
            self.assertLess(abs(float(r["delta"]) / float(r["fine"])), 0.02)
            self.assertGreater(float(r["compact"]), 0)

    def test_infinite_limits(self):
        for r in read("periodic", q=1):
            pairs = read(
                "check" if r["hole"] == "80" else "chains",
                q=1,
                name=r["name"],
                hole=r["hole"],
            )
            self.assertEqual(
                list(map(int, [v["N"] for v in pairs])), [1, 2, 4, 8, 16, 32, 64]
            )
            delta = (float(pairs[-1]["complete"]) - float(pairs[-2]["complete"])) / 32
            self.assertAlmostEqual(delta / float(r["path"]), 1.0, delta=0.0005)

    def test_tensor(self):
        for s in read("surface", q=4):
            name = s["name"]
            vectors = read("tensor", name=name, q=2, r="0.0", z="0.0")
            self.assertEqual(len(vectors), 1)
            t = vectors[0]
            self.assertAlmostEqual(float(t["Er"]), float(t["Ep"]), places=7)
            self.assertAlmostEqual(0.0, float(t["Brz"]), places=7)
            self.assertAlmostEqual(
                float(s["center"]), 2 * (float(t["Er"]) + float(t["Br"])), delta=0.01
            )
            rows = read("profiles", name=name, T=0, method="surface")
            z, f = np.array([(float(r["z"]), float(r["delta"])) for r in rows]).T
            v = scores(z, f, 369, [float(s["left"]), float(s["right"])])
            for k in ("complete", "negative", "window", "longest"):
                self.assertAlmostEqual(v[k], float(s[k]))

    def test_comparison(self):
        manifest = json.loads((ROOT / "manifest.json").read_text())
        self.assertEqual(sum(r["cases"] for r in manifest["runs"].values()), 1964)
        self.assertEqual(len(manifest["finalists"]), 4)
        a, b = [
            read("leaders", method=m, objective="local")[0]["name"]
            for m in ("grid", "surface")
        ]
        self.assertNotEqual(a, b)
        for objective in ("area", "local", "window", "negative", "longest"):
            for m in ("grid", "surface"):
                self.assertGreaterEqual(
                    len(read("leaders", method=m, objective=objective)), 4
                )
