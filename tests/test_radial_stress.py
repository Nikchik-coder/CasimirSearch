import importlib.util
import sys
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.bowl_sources import open_layer
from casimir_search.em.convexity import BOWLS, BOXES, RINGS, SOLIDS, nested_mesh, scene
from casimir_search.em.radial_stress import response
from casimir_search.em.shell import topology

CONTROLS = (
    Path(__file__).resolve().parents[1] / "scripts/campaigns/electromagnetic/controls"
)


class RadialStress(unittest.TestCase):
    def test_subtraction_and_derivative(self):
        def stress(a):
            return response(a, 1.1038, [0.75, 0.753], 24, 76, 45)

        data = stress(0.4)
        np.testing.assert_allclose(data[:3].sum(0), data[3:5].sum(0), atol=2e-13)
        np.testing.assert_allclose(data[:, 0], data[:, 1] + 2 * data[:, 2], atol=2e-13)
        fd = (stress(0.400001) - stress(0.399999))[:3].sum(0) / 0.000002
        np.testing.assert_allclose(data[-1], fd, rtol=2e-7)
        with self.assertRaises(ValueError):
            stress(0.751)

    def test_direct_volume_and_pressure(self):
        x, w = np.polynomial.legendre.leggauss(8)
        r = np.r_[0.75, 0.7519 + 0.0019 * x, 0.7538]
        y = response(0.4, 1.1038, r, 20, 60, 55)
        pr = r**3 * y[:, 1]
        np.testing.assert_allclose(
            pr[:, -1] - pr[:, 0], (r**2 * y[:, 0])[:, 1:-1] @ w * 0.0019, atol=3e-13
        )

    @unittest.skipUnless(importlib.util.find_spec("flint"), "install proof extra")
    def test_certificate_radial_stresses(self):
        sys.path.insert(0, str(CONTROLS))
        self.addCleanup(sys.path.remove, str(CONTROLS))
        from pressure_proof import acb, arb, ctx, integrand

        with ctx.workprec(112):
            r, R, a = map(arb, (".75", "1.1038", ".4"))
            x, w = np.polynomial.legendre.leggauss(24)
            y = response(0.4, 1.1038, 0.75, 3, 24, 16)
            for tag, expected in [
                ("increment", y[1:3, 1].sum()),
                ("center", y[0, 1, 0]),
                ("slope", y[-1, 1, 0]),
            ]:
                fs = [integrand(l, r, R, a, tag) for l in range(1, 4)]
                pressure = sum(
                    weight * sum(float(f(acb(6 * (t + 1)), False).real) for f in fs)
                    for t, weight in zip(x, w, strict=True)
                )
                self.assertAlmostEqual(
                    pressure * 6 / (8 * np.pi**2 * 0.75**4), expected, places=11
                )


class Targets(unittest.TestCase):
    def test_volume_and_clearance(self):
        for name in [*SOLIDS, *BOWLS, *BOXES, *RINGS]:
            with self.subTest(name=name):
                bodies, lower, p, w = scene(name, 14, 4)
                self.assertGreaterEqual(lower, 0.35)
                self.assertAlmostEqual(w.sum(), 1)
                self.assertEqual(len(p), len(w))
                self.assertGreater(np.linalg.det(bodies[0].triangles).sum(), 0)
        for t in nested_mesh(0.4, 1.1038, 2):
            self.assertEqual(topology(t.triangles), (1, 0, 2))

    def test_recess_preserves_target_and_exterior(self):
        def bowl(delta):
            wall, h, p, w = scene("bowl70", 14, 5, delta)
            return wall[0].triangles, h, p, w

        a, _, p, w = bowl(0.0)
        b, h, q, v = bowl(0.05)
        np.testing.assert_array_equal(p, q)
        np.testing.assert_array_equal(w, v)
        np.testing.assert_array_equal(a[:150], b[:150])
        self.assertAlmostEqual(np.linalg.norm(b - a, axis=2).max(), 0.05)
        self.assertGreaterEqual(h, 0.35)
        sa, x, wt = open_layer(70, 0.14, 0.12, 0.05, 8)
        sb, y, weights = open_layer(70, 0.14, 0.12, 0.0, 8)
        np.testing.assert_array_equal(x, y)
        np.testing.assert_array_equal(wt, weights)
        self.assertAlmostEqual(weights.sum(), 1.0)
        self.assertLess(sa.boundary.area.sum(), sb.boundary.area.sum())
        with self.assertRaises(ValueError):
            open_layer(36, 0.14, 0.15, 0.05, 8)
