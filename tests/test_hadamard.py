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


class CurrentTests(unittest.TestCase):
    def test_trace_convention(self):
        from casimir_search.em.integrate import integrate
        from casimir_search.em.mesh import spherical_shell
        from casimir_search.em.panels import PanelRule
        from casimir_search.em.shell import topology
        from casimir_search.em.trace_currents import surface_gradient, torus

        p = np.zeros((1, 3))
        b = [spherical_shell(0.7, 1)]
        e, g, _ = surface_gradient(b, p, np.ones(1), 10, 26)
        field = integrate(
            b, p, order=10, cutoff=26, panels=PanelRule(6, near=1.5), probe_degree=5
        )
        np.testing.assert_allclose(
            e, [field.electric[0], field.magnetic[0]], atol=1e-10
        )
        self.assertTrue(np.all(g[:, 0] < 0) and np.all(g[:, 1] > 0))
        self.assertEqual(topology(torus(0.69, 0.395, 10).triangles), (1, 0, 0))
