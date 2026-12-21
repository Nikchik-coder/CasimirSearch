import unittest

import numpy as np

from casimir_search.em.matched import faceted_area, matched_controls, sheet_area
from casimir_search.em.mesh import spline_points, spline_surface


class MatchedTests(unittest.TestCase):
    def test_smooth_area_height_and_reflection(self):
        for rise in (0.0, 0.3):
            lower, upper = matched_controls(rise)
            self.assertEqual(lower.shape, (5, 5, 3))
            np.testing.assert_array_equal(lower * [1, 1, -1], upper)
            width = 2 * upper[-1, -1, 0]
            self.assertAlmostEqual(sheet_area(width, rise, order=48), 9, places=11)
            uv = np.array([[0, 0], [0.5, 0.5], [1, 1], [0.21, 0.85], [0.67, 0.08]])
            xyz = spline_points(upper, uv)
            np.testing.assert_allclose(xyz[:, :2], width * (uv - 0.5), atol=2e-15)
            np.testing.assert_allclose(
                xyz[:, 2], 0.5 + 2 * rise * ((uv - 0.5) ** 2).sum(1), atol=2e-15
            )
            self.assertAlmostEqual(xyz[:, 2].min(), 0.5)
            self.assertAlmostEqual(xyz[:, 2].max(), 0.5 + rise)
            self.assertLessEqual(width, 3.0)

    def test_faceted_area_refines(self):
        curved = matched_controls(0.3)[0]
        errors = [abs(faceted_area(spline_surface(curved, n)) - 9) for n in (8, 16)]
        self.assertLess(errors[1], 0.26 * errors[0])
