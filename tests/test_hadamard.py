import unittest

import numpy as np

from casimir_search.em.hadamard import Sources, solve
from casimir_search.em.offset_charts import chart, nested, ring, ring_target
from casimir_search.em.shell import Shell
from casimir_search.em.sources import interior


class TestTraces(unittest.TestCase):
    def test_scaled_center(self):
        s = Shell(0.15, target="ball")
        b = chart(s, 7)
        y = chart(s, 12)
        p, w = np.zeros((1, 3)), np.ones(1)
        system = Sources(b, b.xyz * 1.65)
        e, g, spec = solve(system, p, w, y, 14, 32, batch=250)
        f = interior(s, p, 7, 14, 32, 0.65, dual=True)
        np.testing.assert_allclose(e, [f.electric[0], f.magnetic[0]], atol=1e-10)
        np.testing.assert_allclose(e, spec.sum(0))
        np.testing.assert_allclose(
            y.area @ g, -4 * e / np.linalg.norm(b.xyz[0]), rtol=0.025
        )
        self.assertTrue((g[:, 0] < 0).all() and (g[:, 1] > 0).all())

    def test_normals_and_target(self):
        spec = nested(0.05, 0.76, 8, 0.35)
        b = spec.boundary
        self.assertTrue((b.xyz[-1] @ b.normal[-1]) < 0)
        with self.assertRaises(ValueError):
            Sources(b, b.xyz * 1.4)
        torus = ring(9, 0.7, 0.39, 0.4)
        self.assertAlmostEqual(torus.boundary.area.sum(), 4 * np.pi**2 * 0.7 * 0.39)
        p, w = ring_target(4, 0.7, 0.04)
        self.assertAlmostEqual(w.sum(), 1)
        self.assertEqual(len(p), len(w))
        self.assertTrue((w > 0).all())
