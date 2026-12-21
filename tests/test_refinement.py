import unittest

import numpy as np

from casimir_search.em.benchmarks import plane_modes
from casimir_search.em.integrate import integrate
from casimir_search.em.maps import Cube
from casimir_search.em.mesh import square
from casimir_search.em.metrics import column_fractions, measure, variation
from casimir_search.em.observables import infinite_plates
from casimir_search.em.refinement import controlled_pair, scene, sequences, width_series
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

    def test_column_sign_lengths(self):
        # The first column crosses at z=1.5. The second touches zero at
        # z=1 with no negative segment, and the third is negative throughout.
        result = column_fractions([0, 1, 3], [[-2, 1, -1], [-1, 0, -1], [3, 2, -1]])
        self.assertAlmostEqual(result.both, 4 / 9)
        self.assertAlmostEqual(result.linear, 1 / 2)
        self.assertAlmostEqual(result.either, 2 / 3)
        self.assertEqual(result.transitions, 1)
        self.assertEqual(column_fractions([0, 1], [[0], [-1]]).linear, 1)
        with self.assertRaises(ValueError):
            column_fractions([1, 1], [[0], [0]])

    def test_exact_counts(self):
        for shape in ("shell", "flat"):
            for c in sequences(shape)["mesh"]:
                self.assertEqual(sum(len(s.triangles) for s in scene(c, [])), c.faces)
        for c in width_series():
            self.assertEqual(sum(len(s.triangles) for s in scene(c, [])), c.faces)
        self.assertEqual(Cube((0, 0, 0), 0.3, 40).points.shape, (64000, 3))

    def test_subdivision_changes_basis_without_bending_the_surface(self):
        ctrl = np.array([[[i, j, float(i == j)] for j in range(3)] for i in range(3)])
        cases = dict(controlled_pair([ctrl], 4, 1.6))
        a, b, c = cases["base"][0].triangles.transpose(1, 0, 2)
        normals = np.cross(b - a, c - a)
        split = cases["split"][0].triangles.reshape(len(a), 12, 3)
        distances = np.einsum("fi,fki->fk", normals, split - a[:, None])
        np.testing.assert_allclose(distances, 0.0, atol=1e-14)
        self.assertGreater(
            abs(split - cases["resampled"][0].triangles.reshape(split.shape)).max(),
            0.01,
        )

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
