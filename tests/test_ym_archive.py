"""Cross-check every reported moment without a GPU or a new chain."""

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PILOT = ROOT / "results/ym/flux-01"
TOOL = ROOT / "scripts/campaigns/ym"


class Evidence(unittest.TestCase):
    def test_counts(self):
        manifest = json.loads((PILOT / "manifest.json").read_text())
        seeds = []
        with np.load(PILOT / "moments.npz") as f:
            for job, meta in manifest.items():
                self.assertLess(max(meta["probe"]["errors"]), 1e-10)
                for chain in meta["chains"]:
                    name, _, _, seed, _, n, _, size, *_ = chain["config"]
                    seeds.append(seed)
                    self.assertLess(chain["unitarity"], 1e-10)
                    obs = f[name + "_obs"]
                    self.assertEqual(len(obs), n)
                    np.testing.assert_allclose(
                        obs.mean(axis=0), chain["mean"], atol=1e-13
                    )
                    if job != "cpu-01":
                        self.assertEqual(len(f[name + "_blocks"]), n // size)
        self.assertEqual(len(seeds), len(set(seeds)))

    def test_replay(self):
        with tempfile.TemporaryDirectory() as out:
            for script in ("reduce", "checks"):
                subprocess.run(
                    [sys.executable, str(TOOL / (script + ".py")), str(PILOT), out],
                    check=True,
                )
            for path in Path(out).glob("*.csv"):
                with path.open() as a, (PILOT / path.name).open() as b:
                    left = list(csv.reader(a))
                    right = list(csv.reader(b))
                self.assertEqual(len(left), len(right))
                self.assertEqual(left[0], right[0])
                for x, y in zip(zip(*left[1:]), zip(*right[1:])):
                    try:
                        actual = np.asarray(x, float)
                    except ValueError:
                        self.assertEqual(x, y)
                        continue
                    self.assertTrue(np.all(np.isfinite(actual)))
                    np.testing.assert_allclose(
                        actual,
                        np.asarray(y, float),
                        rtol=3e-8,
                        atol=5e-11,
                        err_msg=path.name,
                    )

    def test_identical_references(self):
        with (PILOT / "flux.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        for r in rows:
            self.assertAlmostEqual(
                float(r["rho"]) + float(r["pz"]), float(r["Nz"]), places=9
            )
        with (PILOT / "transverse.csv").open() as stream:
            cross = list(csv.DictReader(stream))

        def key(r):
            return tuple(r[k] for k in ("name", "stout", "R", "T", "t"))

        lookup = {
            key(r): r
            for r in rows
            if r["block"] == "32" and r["tag"] == "plane" and r["denominator"] == "1"
        }
        self.assertEqual(len(lookup), len(cross))
        for r in cross:
            self.assertAlmostEqual(
                float(r["core"]) + float(r["outer"]),
                float(lookup[key(r)]["Nz"]),
                places=11,
            )
            self.assertAlmostEqual(
                float(r["total_se"]), float(lookup[key(r)]["Nz_se"]), places=11
            )
