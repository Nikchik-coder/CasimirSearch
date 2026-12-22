"""Shared-stress conventions, independent evidence and limits of tunnel runs."""

import csv
import json
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/tunnels-01"


def rows(tag):
    with (ROOT / (tag + ".csv")).open() as f:
        return list(csv.DictReader(f))


class TestTunnelArchive(unittest.TestCase):
    def test_runs(self):
        manifest = json.loads((ROOT / "manifest.json").read_text())
        runs = manifest["runs"]
        self.assertEqual(len(runs), 10)
        self.assertEqual(sum(r["cases"] for r in runs.values()), 2531)
        self.assertLessEqual(
            sum(r["seconds"] for r in runs.values() if "peak_MiB" in r), 1800
        )
        for tag in ("grid", "pair", "coated", "search", "refine", "twist"):
            data = rows(tag)
            self.assertEqual(len(data), runs["tunnel-" + tag + "-01"]["cases"])
            for r in data:
                self.assertAlmostEqual(
                    float(r["positive"]) - float(r["negative"]),
                    float(r["complete"]),
                    places=7,
                )
                self.assertAlmostEqual(
                    float(r["physical_body"]),
                    float(r["body"]) + float(r["bath"]) * 40 * float(r["scale"]),
                    places=7,
                )
        self.assertTrue(any(float(r["complete"]) < 0 for r in rows("search")))
        self.assertGreater(
            min(float(r["complete"]) for r in rows("refine") if r["q"] == "3"), 0
        )
        self.assertTrue(all(float(r["local"]) > 0 for r in rows("coated")))

    def test_bulk_and_ends(self):
        train = next(r for r in rows("train") if r["path"] == "twist-71")
        for k in ("plus", "minus"):
            self.assertLess(
                abs(float(train["added_" + k]) / float(train["period_" + k]) - 1), 0.004
            )
        self.assertGreater(float(train["extra_signed"]), 22000)
        # Keep the independent discrepancy visible.
        self.assertGreater(float(rows("ends")[-1]["ratio"]), 20)
        pairs = rows("twist")
        for r in pairs:
            if r["name"] == "twist_1":
                s = next(
                    a
                    for a in pairs
                    if a["q"] == r["q"]
                    and a["scale"] == r["scale"]
                    and a["name"] == "twist_-1"
                )
                for k in ("local", "positive", "negative"):
                    np.testing.assert_allclose(
                        float(r[k]), float(s[k]), rtol=1e-6, atol=1e-6
                    )

    def test_near_balance(self):
        data = [r for r in rows("weak") if float(r["target"]) == 10]
        self.assertEqual(len(data), 31)
        self.assertGreater(min(float(r["negative"]) for r in data), 10)
        r = min(data, key=lambda a: float(a["ratio"]))
        self.assertAlmostEqual(float(r["ratio"]), 1.00134306, places=7)
        self.assertAlmostEqual(float(r["ratio"]), float(r["wall_ratio"]), places=8)
        self.assertAlmostEqual(
            float(r["ratio"]), float(rows("harmonics")[25]["ratio"]), places=7
        )
        for v in rows("period"):
            self.assertLess(abs(float(v["cylinder"])), 1e-12)
            self.assertLess(abs(float(v["closure"])), 1e-7)
            self.assertGreater(float(v["ratio"]), 1)

    def test_long_waves(self):
        a, b = rows("expansion")[-2:]
        self.assertAlmostEqual(float(b["linear"]), float(b["first"]), places=8)
        self.assertLess(abs(float(a["curvature"]) - float(b["first"])), 1e-5)
        self.assertLess(abs(float(b["gradient"])), 1e-6)
        for r in rows("curvature"):
            if float(r["scale"]) == 256:
                self.assertLess(float(r["relative_l2"]), 0.03)
        self.assertLess(max(float(r["fraction"]) for r in rows("bounds")), 0.034)
        for r in rows("fits"):
            if r["family"].startswith("0."):
                self.assertLess(abs(float(r["alpha"]) - 2), 0.004)
