"""Cross-check the archived campaigns without launching any field calculation."""

import csv
import hashlib
import json
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.observables import minimum_null_stress
from casimir_search.em.shell import Shell, build

ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/shells-01"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


class ShellEvidence(unittest.TestCase):
    def test_hashes_geometry_and_tensors(self):
        count = 0
        for file in ROOT.glob("*-01/manifest.json"):
            meta = json.loads(file.read_text())
            self.assertEqual(meta["attempts"][-1]["exit"], 0)
            rows = read(file.with_name("scores.csv"))
            count += len({row["key"] for row in rows})
            self.assertEqual(len(rows), meta["requests"])
            self.assertEqual(len({r["key"] for r in rows}), meta["solves"])
            self.assertEqual({r["device"] for r in rows}, {"0", "1"})
            for row in rows:
                key = json.dumps(
                    [meta["inputs"][row["name"]], meta["rules"][row["level"]]],
                    sort_keys=True,
                    allow_nan=False,
                ).encode()
                self.assertEqual(hashlib.sha256(key).hexdigest(), row["key"])
                self.assertGreaterEqual(float(row["clearance"]), 0.35 - 1.0e-9)
                self.assertLessEqual(float(row["area"]), 18.0)
                self.assertAlmostEqual(
                    float(row["mean"]),
                    float(row["electric"]) + float(row["magnetic"]),
                    places=8,
                )
                self.assertAlmostEqual(
                    float(row["mean"]),
                    sum(float(row["T" + str(i) * 2]) for i in range(1, 4)),
                    places=8,
                )
                if row["relaxation"]:
                    value = float(row["relaxation"])
                    self.assertLessEqual(value, float(row["mean"]))
                    self.assertGreaterEqual(value, float(row["magnetic"]) - 1e-8)
                    self.assertAlmostEqual(
                        float(row["envelope_trace"]), float(row["mean"]), places=9
                    )
        self.assertEqual(count, 2816)

    def test_parent(self):
        with np.load(ROOT / "free-01/A-fine18.npz") as f:
            bodies, _ = build(Shell(0.15), 18)
            np.testing.assert_allclose(f["triangles"], bodies[0].triangles, atol=2e-11)
        with np.load(ROOT / "check-01/offset-dual18.npz") as f:
            t = np.einsum("i,ijk->jk", f["w"], f["t"])
            np.testing.assert_allclose(
                t, t[0, 0] * np.diag([1.0, 1 / 3, 1 / 3, 1 / 3]), atol=1.0e-10
            )
            self.assertAlmostEqual(minimum_null_stress(t), 4 * t[0, 0] / 3, places=9)
            np.testing.assert_allclose(f["spectrum"][:, 2:].sum(), t[0, 0], atol=1e-12)
        with np.load(ROOT / "check-01/sphere-dual18.npz") as f:
            row = read(ROOT / "limits.csv")[-1]
            for k in ("e", "m"):
                coefficient = float(
                    row["sphere_center_E" if k == "e" else "sphere_center_B"]
                )
                self.assertAlmostEqual(
                    f[k][-4] * (0.35 + 0.15 * np.sqrt(3)) ** 4, coefficient, places=7
                )

    def test_conclusions(self):
        sites = read(ROOT / "sensitivity.csv")
        self.assertEqual(len(sites), 98)
        self.assertEqual(len({s["orbit"] for s in sites}), 6)
        for s in sites:
            self.assertGreater(float(s["direct"]), 0.0)
            for width in ("0.14", "0.07", "0.035"):
                self.assertGreater(
                    float(s["slope_" + width]), float(s["spread_" + width])
                )
        pairs = read(ROOT / "paired.csv")
        self.assertEqual(len(pairs), 22)
        challenge = next(r for r in pairs if r["challenger"] == "A-zones-cma1.1")
        self.assertLess(float(challenge["mesh18"]), 0.0)
        self.assertGreater(float(challenge["matched18"]), 0.0)
        self.assertAlmostEqual(
            float(challenge["matched18"]), float(challenge["check"]), delta=5e-6
        )
        data = read(ROOT / "equal_volume.csv")
        for field in ("mean", "mesh_mean"):
            self.assertEqual(
                min(data, key=lambda d, k=field: float(d[k]))["target"], "ball"
            )
        for field in ("min_mean_null", "mesh_min_mean_null"):
            self.assertEqual(
                min(data, key=lambda d, k=field: float(d[k]))["target"], "ellipsoid"
            )
        page = (ROOT / "report.html").read_text()
        payload = json.JSONDecoder().raw_decode(page.split("const data=", 1)[1])[0]
        self.assertEqual(len(payload["models"]), 19)
        self.assertEqual(len(payload["sites"]), 98)
        self.assertEqual(len(payload["comparisons"]), len(pairs))
