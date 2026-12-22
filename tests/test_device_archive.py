"""Paired physical and accounting checks on portable device evidence."""

import csv
import json
import unittest
from pathlib import Path

import numpy as np

ROOT = (
    Path(__file__).resolve().parents[1] / "results" / "electromagnetic" / "devices-01"
)


def rows(name, q=None):
    with (ROOT / (name + ".csv")).open() as stream:
        return [r for r in csv.DictReader(stream) if q is None or r["q"] == str(q)]


class DeviceEvidence(unittest.TestCase):
    def test_reference(self):
        v = rows("verified", 1)
        self.assertEqual(len(v), 21)
        np.testing.assert_allclose(
            [float(r["energy"]) for r in v[:3]], [2.059, 2.146, 2.823], atol=0.0005
        )
        for r in v:
            self.assertAlmostEqual(float(r["mean"]), float(r["direct"]), places=10)
            for tag in ("", "all_"):
                net = float(r[tag + "net"])
                self.assertAlmostEqual(
                    net, float(r[tag + "positive"]) - float(r[tag + "energy"]), places=8
                )
                self.assertAlmostEqual(
                    net,
                    float(r[tag + "electric"]) + float(r[tag + "magnetic"]),
                    places=8,
                )
                self.assertAlmostEqual(
                    4 * net / 3,
                    float(r[tag + "positive_nec"]) - float(r[tag + "nec"]),
                    places=8,
                )
        self.assertLess(
            max(abs(float(v["residual"])) for v in rows("independent")), 1e-8
        )
        signs = rows("wide", 1)
        for s in signs:
            self.assertEqual(
                int(s["count"]), int(s["field"] not in ("electric", "magnetic"))
            )
        self.assertTrue(
            all(
                float(s["first"]) > 112.5
                for s in signs
                if s["nm"] == "510" and s["field"].startswith("null")
            )
        )

    def test_boards(self):
        scores = rows("leaders")
        for T in ("4", "20", "77", "150", "225", "300"):
            for name in ("energy", "nec", "specific"):
                block = [
                    float(v[name])
                    for v in scores
                    if v["T"] == T and v["objective"] == name
                ]
                self.assertEqual(len(block), 11)
                self.assertEqual(sorted(block, reverse=True), block)

    def test_array(self):
        records = json.loads((ROOT / "manifest.json").read_text())
        self.assertEqual(sum(r["cases"] for r in records.values() if "cases" in r), 543)
        a = rows("array")
        for r in a:
            if float(r["a"]) == 0:
                x = next(
                    v
                    for v in rows("lattice")
                    if v["nm"] == "366"
                    and v["lattice"] == "FCC"
                    and v["L"] == r["L"]
                    and v["q"] == r["q"]
                )
                self.assertAlmostEqual(
                    float(r["change"]), float(x["correction"]), places=10
                )
        for r in rows("coating", 1):
            if r["direct"]:
                self.assertAlmostEqual(float(r["mean"]), float(r["direct"]), places=6)
        for t in (34, 35):

            def get(name, t=t):
                return [
                    v
                    for v in rows(name)
                    if int(v["t"]) == t
                    and int(v["nm"]) == 366
                    and float(v["a"]) == 0.09
                    and float(v["b"]) == 0.0525
                ]

            variants = {int(v["q"]): float(v["at140"]) for v in get("free")}
            self.assertLess(abs(variants[2] - variants[5]), 0.0001)
            row = get("array")[-1]
            signed = variants[2] + float(row["mJ_change"])
            self.assertLess(signed, -2.92)
            self.assertAlmostEqual(float(row["pitch"]) - 0.977875 * (366 + 2 * t), 50)
        self.assertIn("Periodic FCC", (ROOT / "report.html").read_text())

    def test_connected_host(self):
        bulk = rows("web", 3)
        check = rows("web_check", 2)
        self.assertEqual(len(check), 1)
        self.assertEqual(len(rows("web_grid")), 324)
        best = min(bulk, key=lambda r: float(r["signed"]))
        self.assertEqual(best["nm"], "335")
        self.assertGreater(float(best["signed"]), float(best["unpaired"]))
        self.assertAlmostEqual(
            float(best["signed"]), float(check[0]["signed"]), places=8
        )
        self.assertLess(
            max(abs(float(v["residual"])) for v in rows("web_check")), 1e-10
        )
        self.assertGreater(float(best["kg_m3"]), 1200)
