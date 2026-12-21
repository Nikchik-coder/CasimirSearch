import unittest

import numpy as np

from casimir_search.em.benchmarks import plane_modes
from casimir_search.em.integrate import integrate
from casimir_search.em.maps import Cube
from casimir_search.em.mesh import square
from casimir_search.em.metrics import measure, variation
from casimir_search.em.observables import infinite_plates
from casimir_search.em.refinement import scene, sequences, width_series
from casimir_search.em.solver import solve


class ConvergenceTests(unittest.TestCase):
    def test_signed_measures(self):
        values = measure([-2.0, 0.0, 1.0, -1.0], 8.0)
        self.assertEqual(values.mean, -0.5)
        self.assertEqual(values.negative_energy, -6.0)
        self.assertEqual(values.negative_volume, 4.0)
        self.assertEqual(variation(0.0, 0.0), 0.0)
        self.assertTrue(np.isinf(variation(0.0, -1.0)))
        self.assertAlmostEqual(variation(-1.0, -0.97), 0.03)
        with self.assertRaises(ValueError):
            measure([np.nan], 1.0)

    def test_exact_counts(self):
        for shape in ("shell", "flat"):
            for c in sequences(shape)["mesh"]:
                self.assertEqual(sum(len(s.triangles) for s in scene(c, [])), c.faces)
        for c in width_series():
            self.assertEqual(sum(len(s.triangles) for s in scene(c, [])), c.faces)
        self.assertEqual(Cube((0, 0, 0), 0.3, 40).points.shape, (64000, 3))

    def test_batched_tensor(self):
        scene = [square(2, z, 3) for z in (-0.5, 0.5)]
        p = Cube((0, 0, 0), 0.3, 3).points
        actual = integrate(scene, p, order=10, cutoff=24, batch=11)
        expected = solve(scene, p, order=10, cutoff=24)
        np.testing.assert_allclose(actual.tensor, expected.tensor, atol=1e-12)
        np.testing.assert_allclose(
            actual.density, actual.electric + actual.magnetic, atol=1e-13
        )

    def test_limits(self):
        self.assertEqual(integrate([], [[0, 0, 0]]).density.item(), 0.0)
        for z in (0.3, 0.6):
            e, b = plane_modes(z)
            self.assertAlmostEqual(e, 3 / (32 * np.pi**2 * z**4), places=11)
            self.assertAlmostEqual(e + b, 0.0, places=14)
            self.assertAlmostEqual(
                sum(plane_modes(z, 1)), infinite_plates(1)[0, 0], places=11
            )
