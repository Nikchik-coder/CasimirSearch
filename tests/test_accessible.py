import unittest

import numpy as np

from casimir_search.em.accessible import measure, physical, stress_scores, survival
from casimir_search.em.cavity import image_density
from casimir_search.em.interiors import cube_octant, cube_tensor, spherical, unit_rule


class Accessible(unittest.TestCase):
    def test_strict_volume(self):
        r = [-3, 1, -1, 0]
        w = [0.5, 0.5, 0.25, 0.25]
        s = measure(r, w)
        self.assertEqual(s["signed"], -1.25)
        self.assertEqual(s["ratio"], 3.5)
        np.testing.assert_array_equal(survival(r, w, [0, 1, 3]), [0.75, 0.5, 0])
        self.assertIsNone(measure([-1], [1])["ratio"])
        self.assertAlmostEqual(physical(-1, 1, 1e-6)["J_m3"], -0.0316152677, places=7)

    def test_images(self):
        p, w = cube_octant(0.3, 4)
        t = cube_tensor(unit_rule(4)[0] * 0.15, 1.0)
        np.testing.assert_allclose(image_density(p), t[:, 0, 0], atol=1e-11)
        np.testing.assert_allclose(t, t.transpose(0, 2, 1))
        m = stress_scores(t, w, octant=True)
        self.assertAlmostEqual(m["mean"] / 3, m["pressure2"])
        self.assertLess(m["peak"], m["mean"])
        x = np.array([0, 0.1, 0.2])
        y = cube_tensor(x, 1)
        np.testing.assert_allclose(cube_tensor(2 * x, 2) * 16, y)

    def test_inner_limit(self):
        a = spherical(1.0, np.array([0.1, 0.2]), 0)[0]
        np.testing.assert_allclose(a[0], a[1] + 2 * a[2])
        self.assertLess(a[0, 1], a[0, 0])
