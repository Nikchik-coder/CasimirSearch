import unittest

import numpy as np
from scipy.spatial import ConvexHull

from casimir_search.em.cells import (
    FOAMS,
    NAMES,
    array,
    boundary,
    channel,
    motif,
    planes,
    vertices,
    volume,
)
from casimir_search.em.enclosure import area
from casimir_search.em.films import stress
from casimir_search.em.stacks import finite_stack, gap_stress, mirror


class Cells(unittest.TestCase):
    def test_cells(self):
        for name in NAMES[:-1]:
            v = vertices(name)
            self.assertAlmostEqual(-planes(v)[:, 3].max(), 0.5)
            t = boundary(v, 0, 6)[0].triangles
            self.assertAlmostEqual(volume(t), ConvexHull(v).volume)
        b, _ = boundary(vertices("cube"), 0.35, 7)
        # Plane support for the central ball on each chord.
        a, b, c = b.triangles.transpose(1, 0, 2)
        n = np.cross(b - a, c - a)
        self.assertGreater(
            np.min(abs((a * n).sum(1)) / np.linalg.norm(n, axis=1)), 0.499
        )

    def test_tilings(self):
        for name in FOAMS:
            M, cells = motif(name)
            self.assertEqual(len(list(array(name, (2, 1, 1)))), 2 * len(cells))
            if name not in ("spheres", "rounded"):
                self.assertAlmostEqual(
                    sum(ConvexHull(v).volume for _, v in cells), np.linalg.det(M)
                )
        for w in (0.2, 0.4, 0.6):
            b = channel([(0, 0, 0), (1, 0, 0)], 8, w)
            self.assertAlmostEqual(area(b), 12 + 0.8 * w - 2 * w * w)

    def test_stacks(self):
        for T in (0, 300):
            for m in ("PEC", "Al", "Au", "Ag"):
                data, field = gap_stress(
                    1e-6, 50e-9, m, T, left=1, right=1, order=64, cut=50
                )
                ref = stress(1e-6, m, T, 50e-9, order=64, cut=50)
                self.assertAlmostEqual(data["mean"], ref["total_mean"], 12)
                self.assertAlmostEqual(data["load"], ref["net_load"], 12)
                np.testing.assert_allclose(field, field[::-1], atol=2e-15)
                self.assertAlmostEqual(2 * data["px"] + data["pz"], data["mean"])
        with self.assertRaises(ValueError):
            gap_stress(10e-9, 50e-9, "Au")
        for d, f in finite_stack(4, 1e-6, 0, "PEC"):
            self.assertAlmostEqual(d["mean"], -(np.pi**2) / 720, 10)
            np.testing.assert_allclose(f, d["mean"])
        self.assertAlmostEqual(mirror(0.2, 0.8, 0.9, None), mirror(0.2, 0.8, 0.9, 100))

    def test_curved_film(self):
        from casimir_search.em.coated import coating
        from casimir_search.em.radial_medium import medium

        k = np.array([0.0, 0.01, 2.0, 10.0, 300.0])
        for l, (p, q) in enumerate(coating(k, k, np.ones_like(k), 0.5, 0.51, 22), 1):
            if l == 1:
                g = 0.5 * k
            g = l + (0.5 * k) ** 2 / (l + g)
            np.testing.assert_allclose(p, g, atol=1.0e-11)
            np.testing.assert_allclose(q, g, atol=1.0e-11)
        args = (0, 0.5, [0.05, 0.15], 1e-6, "Au", 24, 80, 40)
        for temp in (0, 300):
            np.testing.assert_allclose(
                medium(*args, temperature=temp),
                medium(*args, temperature=temp, film=1.0e-4),
                atol=1.0e-10,
            )
            thin = medium(*args, temperature=temp, film=50.0e-9)
            np.testing.assert_allclose(thin[:, 1] + 2 * thin[:, 2], thin[:, 0])

    def test_bcs(self):
        from casimir_search.em.bcs import Nitride

        for T in (0, 4):
            m = Nitride(T)
            g = m.correction([0, 1e-10, 1.0e-4, 0.001, 0.1, 1.0])
            self.assertTrue(np.all(np.diff(g[1:]) < 0))
            self.assertTrue(0.012 < g[0] < 0.017)
            self.assertAlmostEqual(g[0], g[1], 6)
        np.testing.assert_array_equal(Nitride(20).correction([0, 1]), [0.0, 0.0])

    def test_device_contract(self):
        from casimir_search.em.devices import frontier, project, shell_count

        self.assertEqual(shell_count(3, 1, 1, "sc"), 27)
        self.assertEqual(shell_count(1 + np.sqrt(2), 1, 1, "fcc"), 14)
        row = {
            "model": "Al",
            "T": 300,
            "nm": 500,
            "t": 50,
            "mean": -1.0,
            "positive": 0.0,
            "negative": 1.0,
            "occupied": 1.0,
            "peak_stress": 0.5,
        }
        a = project(row, "fcc", 0.001)
        b = project(row, "sc", 0.001)
        self.assertLess(a["device_J_m3"], b["device_J_m3"])
        self.assertAlmostEqual(a["random_null"], a["device_null"])
        self.assertAlmostEqual(a["J_kg"], b["J_kg"])
        self.assertEqual(list(frontier([a, dict(a, T=4)])), [a])
