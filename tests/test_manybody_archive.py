import csv
import json
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.manybody import irreducible, orders

ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/mechanism-01"


def rows(folder, file="scores.csv"):
    with (ROOT / folder / file).open() as stream:
        return list(csv.DictReader(stream))


class ManyBodyArchive(unittest.TestCase):
    def test_orders(self):
        for folder in (".", "orders"):
            raw = rows(folder)
            by_level = {r["level"] for r in raw if r["name"].startswith("mask-")}
            for level in by_level:
                masks = {
                    int(r["name"][5:]): float(r["mean"])
                    for r in raw
                    if r["name"].startswith("mask-") and r["level"] == level
                }
                terms = irreducible(masks, 6)
                expected = np.array(
                    [
                        float(r["mean"])
                        for r in rows(folder, "orders.csv")
                        if r["level"] == level
                    ]
                )
                np.testing.assert_allclose(orders(terms), expected, rtol=0, atol=2e-13)
                self.assertAlmostEqual(expected.sum(), masks[63], places=12)
                self.assertLess(expected[1], 0)
                self.assertGreater(expected[2:].sum(), 0)

    def test_coverage(self):
        for folder in (
            ".",
            "scaling",
            "edges",
            "box",
            "orders",
            "volume",
            "focus",
            "finalists",
        ):
            info = json.loads((ROOT / folder / "summary.json").read_text())
            self.assertEqual(len({r["key"] for r in rows(folder)}), info["evaluations"])
            self.assertEqual(info["attempts"][-1]["exit"], 0)
        self.assertEqual(len(rows("scaling")), 156)
        self.assertEqual(len(rows("box", "scores.csv")), 871)
        self.assertEqual(len(rows(".", "targets.csv")), 12)
        for folder in (".", "volume", "focus"):
            gaps = {
                float(r["name"][4:])
                for r in rows(folder)
                if r["name"].startswith("gap-")
            }
            self.assertEqual(gaps, {0.30, 0.20, 0.10, 0.075, 0.05, 0.025, 0.01})
