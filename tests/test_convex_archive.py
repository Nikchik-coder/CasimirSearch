import csv
import json
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/convex-01"


def rows(name):
    with (ROOT / name).open() as stream:
        return list(csv.DictReader(stream))


class ConvexArchive(unittest.TestCase):
    def test_paired_energies(self):
        manifest = json.loads((ROOT / "manifest.json").read_text())
        data = {r["key"]: float(r["U"]) for r in rows("fields.csv")}
        self.assertEqual(len(data), 90)
        with np.load(ROOT / "traces.npz") as traces:
            self.assertEqual(len(traces.files), 180)
            for run in ("convex-01", "bowl-01"):
                for r in manifest[run]["records"]:
                    key = r["key"]
                    self.assertAlmostEqual(
                        traces[key + "-spectrum"].sum(), data[key], places=11
                    )
                    self.assertAlmostEqual(
                        traces[key].sum(axis=1).min(), r["gmin"], places=10
                    )
        for tag in ("bowl", "dual"):
            for cut in (50, 70):
                key = f"{tag}{cut}-2-"
                self.assertLess(data[key + "0.05"], data[key + "0.0"] - 0.0027)

    def test_interval_archive(self):
        try:
            from flint import arb
        except ImportError:
            self.skipTest("optional proof extra")
        cert = {r["observable"]: arb(r["ball"]) for r in rows("certified.csv")}
        self.assertTrue(cert["gain0"] > 20.5799)
        self.assertTrue(
            cert["gain0"].overlaps(100 * (cert["outer"] / cert["U400"] - 1))
        )
        bounds = rows("family.csv")
        self.assertEqual(len(bounds), 32)
        for i in range(55):
            self.assertTrue(
                sum(arb(r[f"bin{i}"]) for r in bounds) - 0.00005512 > 1.78896
            )
        early, late = rows("crossing.csv")
        self.assertTrue(arb(early["integral"]) < 0 < arb(late["integral"]))
