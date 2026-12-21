import unittest

import numpy as np

from casimir_search.em.integrate import integrate
from casimir_search.em.mesh import Surface, square
from casimir_search.em.mirror import integrate_mirror
from casimir_search.em.panels import PanelRule


class MirrorTests(unittest.TestCase):
    def test_exact_parity_reduction(self):
        vertices = square(1.2, -0.55, 3).triangles.copy()
        vertices[:, :, 2] += 0.12 * vertices[:, :, 0] ** 2 - 0.18 * vertices[:, :, 1]
        pair = [Surface(vertices), Surface(vertices * [1, 1, -1])]
        probes = np.array([[0.13, 0.14, 0.12], [0.1, 0, 0], [0.15, -0.06, -0.2]])
        for options in ({}, {"panels": PanelRule(5, near=1.0), "probe_degree": 5}):
            direct = integrate(pair, probes, order=16, **options)
            reduced = integrate_mirror(pair, probes, order=16, batch=2, **options)
            self.assertEqual(direct.edges, reduced.edges)
            for attr in ("tensor", "electric", "magnetic"):
                np.testing.assert_allclose(
                    getattr(reduced, attr),
                    getattr(direct, attr),
                    atol=2e-12,
                    rtol=1e-11,
                )

    def test_refuse_asymmetry_and_cross_gap_corrections(self):
        p = [[0, 0, 0]]
        pair = [square(3, z, 3) for z in (-0.5, 0.5)]
        with self.assertRaises(ValueError):
            integrate_mirror(pair, p, panels=PanelRule(near=1.5))
        with self.assertRaises(ValueError):
            integrate_mirror([pair[0], pair[1].translated([0, 0, 0.01])], p)
