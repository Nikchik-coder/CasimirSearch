"""Portable clearance campaign invariants, independent of GPU libraries."""

import csv
import json
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.gap_shapes import boundary, shape
from casimir_search.em.interiors import cube_tensor
from casimir_search.em.radial_medium import medium

ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/clearance-01"


def read(name):
    with (ROOT / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


class InteriorChecks(unittest.TestCase):
    def test_octant_conservation(self):
        points = np.array([0.032, 0.128, 0.21])
        h = 1e-5
        x = np.r_[points - h, points, points + h]
        t = cube_tensor(x, 1).reshape(9, 9, 9, 4, 4)
        g = cube_tensor(x, 1, separable=True)
        np.testing.assert_allclose(
            t[..., 0, 0], g[:, :, None] + g[None, :, :] + g[:, None, :]
        )
        jac = []
        for i in range(3):
            idx = np.arange(3) + 3
            idx[i] += 3
            hi = t[tuple(idx)][i + 1, 1:]
            idx[i] -= 6
            jac.append((hi - t[tuple(idx)][i + 1, 1:]) / (2 * h))
        np.testing.assert_allclose(np.sum(jac, axis=0), 0, atol=2e-7)

    def test_chart(self):
        for h in (0.5, 0.2, 0.01):
            for name in ("offset", "face", "edge", "corner", "oval", "wave"):
                s, k, area = shape(h, name)
                x, t, _ = boundary(s, name, 6, 0.22)
                d = np.linalg.norm(np.maximum(abs(x / k) - 0.15, 0), axis=1)
                self.assertGreaterEqual(d.min(), h - 1.0e-10)
                self.assertLessEqual(area, 18)
                np.testing.assert_allclose(np.linalg.norm(t, axis=2), 1.0)

    def test_load_limits(self):
        vals = medium(0.4, 1, [0.4, 1], 1e-6, "PEC", 55, 90, 75, interface_changes=True)
        self.assertTrue((vals < 0).all())
        np.testing.assert_array_equal(
            medium(
                0.4, 1, [0.4, 1], 1e-6, "vacuum", 55, 90, 75, interface_changes=True
            ),
            [0, 0],
        )


class Archive(unittest.TestCase):
    def test_artifact_rejection(self):
        from casimir_search.em.accessible import pec_floor

        rows = read("floor")
        self.assertEqual(len(rows), 288)
        failed = {x["key"] for x in rows if int(x["below_floor"])}
        self.assertIn("offset-0.01-1", failed)
        self.assertNotIn("offset-0.35-1", failed)
        with self.assertRaises(ValueError):
            pec_floor(0)

    def test_fields(self):
        m = json.loads((ROOT / "manifest.json").read_text())
        self.assertLess(sum(m[r]["seconds"] for r in ("gap-01", "gap-check-01")), 1800)
        rows = read("fields")
        self.assertEqual(len(rows), 288)
        with np.load(ROOT / "stress.npz") as data:
            self.assertEqual(set(data.files), {r["key"] for r in rows})
            for row in rows:
                t = data[row["key"]]
                self.assertEqual(t.shape, (int(row["grid"]), 11))
                np.testing.assert_allclose(
                    t[:, 5:8].sum(1), t[:, 4], rtol=1.0e-9, atol=2.0e-8
                )
                self.assertAlmostEqual(t[:, 3].sum(), 0.027)
                np.testing.assert_allclose(
                    t[:, 3] @ t[:, 4] / 0.027, float(row["mean"]), rtol=1.0e-9
                )

    def test_physical(self):
        data = [r for r in read("thermal") if r["q"] == "1"]
        self.assertEqual(len(data), 1464)
        for row in read("physical"):
            key = ("nm", "T", "model")
            pool = [r for r in data if all(r[k] == row[k] for k in key)]
            self.assertEqual(len(pool), 24)
            best = min(pool, key=lambda r: float(r["total"]))
            self.assertEqual(float(best["a"]), float(row["a"]))
            np.testing.assert_allclose(
                float(best["total"]), float(row["mean"]), rtol=1.0e-7, atol=2.0e-7
            )
            if row["T"] == "300" and row["model"] != "PEC":
                self.assertGreater(float(row["mean"]), 0)

    def test_planar_limits(self):
        for name in ["planar_limit", "warm_limit"]:
            rows = read(name)
            for i in range(0, len(rows), 3):
                for a, b in [("U", "plane"), ("p", "p_plane")]:
                    errors = [abs(float(r[a]) - float(r[b])) for r in rows[i : i + 3]]
                    self.assertLess(errors[-1], errors[0])
                    self.assertLess(errors[-1], 3.0e-5)

    def test_volume(self):
        with np.load(ROOT / "curves.npz") as curves:
            for r in read("volume"):
                if r["q"] == "1":
                    u, w = curves[r["kind"] + "-" + r["h"]].T
                    self.assertAlmostEqual(w.sum(), float(r["volume"]))
                    self.assertAlmostEqual(w @ np.maximum(0, -u), float(r["negative"]))
        for r in read("threshold"):
            v = [float(val) for k, val in r.items() if k.startswith("V")]
            self.assertTrue((np.diff(v) < 1.0e-10).all())
            self.assertAlmostEqual(
                v[0], (2 * (float(r["size"]) - float(r["delta"]))) ** 3
            )

    def test_interval_signs(self):
        try:
            from flint import arb
        except ImportError:
            self.skipTest("Optional proof extra")
        cert = {r["key"]: arb(r["ball"]) for r in read("interior")}
        self.assertEqual(len(read("terms")), 550)
        self.assertTrue(cert["U490"] < cert["removed"] < cert["U550"])
        self.assertTrue(cert["slope480"] < 0 < cert["slope495"])
        a, b = read("dipole_transition")
        self.assertTrue(arb(a["C3"]) < 0 < arb(b["C3"]))
        self.assertTrue(arb(read("bound")[1]["ball"]) < 0.068022183815)
