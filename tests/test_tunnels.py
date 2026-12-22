import unittest

import numpy as np

from casimir_search.em.guide_modes import cylinder, derivative, periodic
from casimir_search.em.helical import helical
from casimir_search.em.ripple import variation
from casimir_search.em.tube_bounds import BEAM, ROOT, distance, limit, weighted
from casimir_search.em.tunnels import FAMILIES, bore, split


class TestTunnels(unittest.TestCase):
    def test_continuous_clearance(self):
        for name in (*FAMILIES, "ripple_4_0.002", "40_67_40_40_75_40_69"):
            r = bore(name, np.linspace(0, 1, 4097))
            self.assertAlmostEqual(r.min(), 40)
            self.assertLess(r.max(), 215)
        with self.assertRaises(ValueError):
            bore("41_41_41_41_41_41_41", [0])
        for turns in (None, 1, -1, 4):
            xy = helical(8, turns, 16, 30).triangles[:, :, :2]
            v = xy / np.linalg.norm(xy, axis=2, keepdims=True)
            other = np.linalg.norm(v - v[:, :1], axis=2).argmax(axis=1)
            bisector = v[:, 0] + v[np.arange(len(v)), other]
            bisector /= np.linalg.norm(bisector, axis=1, keepdims=True)
            self.assertAlmostEqual((xy * bisector[:, None]).sum(2).min(), 1)

    def test_clipping_and_repayment(self):
        z = np.linspace(-100, 100, 401)
        f = z**2 / 100 - 1
        data = split(z, f, 80)
        self.assertAlmostEqual(data["span"], 20)
        self.assertAlmostEqual(data["negative"], 40 / 3, places=4)
        self.assertAlmostEqual(data["repay"], 10 * (np.sqrt(3) - 1), places=4)
        self.assertAlmostEqual(data["positive"] - data["negative"], data["complete"])
        self.assertIsNone(split(z, np.ones_like(z), 80)["ratio"])
        self.assertIsNone(split(z, -np.ones_like(z), 80)["repay"])

    def test_two_formulations(self):
        self.assertLess(abs(cylinder(36, 20)), 1e-12)
        self.assertLess(abs(derivative(0, 40, 19)), 1e-12)
        q = 1.5
        a, b, c = variation(q, 96, 16)
        self.assertAlmostEqual(b, derivative(-q, 45, 19), places=7)
        self.assertGreater(a, 0)
        self.assertGreater(c, 0)
        r = periodic(4, 0.001, 0)
        self.assertAlmostEqual(r["linear"], r["slope"], places=6)
        self.assertLess(abs(r["closure"]), 1e-10)
        self.assertGreater(r["ratio"], 1)

    def test_sampling_bound(self):
        self.assertAlmostEqual(BEAM, ROOT**4)
        self.assertLess(BEAM, 16 * np.pi**4 / 3)
        self.assertAlmostEqual(limit(400, 40) / limit(800, 80), 16)
        self.assertAlmostEqual(limit(1e6, 40) / limit(2e6, 40), 4, places=6)
        t = np.linspace(-0.5, 0.5, 301)
        self.assertAlmostEqual(weighted(t, 3 + t), 3)
        a, b = distance(60, 40, 10)
        self.assertTrue(0 < a < b)
        self.assertLess(b, distance(60, 40, 10, 0.9)[1])
