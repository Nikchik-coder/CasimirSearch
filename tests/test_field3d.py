"""Small regressions independent of the GPU backend."""

import unittest
from pathlib import Path

import numpy as np

from casimir_search.field3d import (
    R0,
    aligned,
    cylinder,
    geometry,
    objective,
    regular,
    sphere_exact,
    sphere_test,
    stress,
    whole_ray,
)
from casimir_search.single_layer import nystrom

PILOT = Path(__file__).resolve().parents[1] / "results/shapes_3d/pilot"


class ScalarTests(unittest.TestCase):
    def test_fixed_volume_and_clearance(self):
        for layout in (regular, aligned):
            bodies, axes = geometry(layout(1.05, -0.25, 0.18, 0.7))
            np.testing.assert_allclose(np.linalg.det(axes), R0**3, rtol=1e-12)
            np.testing.assert_allclose(
                np.linalg.norm((bodies - axes[:, 0])[:, :2], axis=1), 1.0, atol=1e-14
            )
        with self.assertRaisesRegex(ValueError, "intersect"):
            geometry(aligned(0.1))
        with self.assertRaisesRegex(ValueError, "probe"):
            stress((bodies, axes), bodies[:1])

    def test_cylinder_measure(self):
        p, w = cylinder(2, 9, 5)
        np.testing.assert_allclose(w.sum(), 1)
        np.testing.assert_allclose(w @ p**2, [0.35**2 / 4] * 2 + [0.4**2 / 3])

    def test_sphere_partial_waves(self):
        ref = sphere_exact()
        np.testing.assert_allclose(sphere_test(96, nf=24), ref, rtol=1e-3)
        sphere = (np.array([[0, 0, 1.34]]), R0 * np.eye(3)[None])
        value = nystrom(sphere, np.zeros((1, 3)), np.ones(1), n=160)[0]
        np.testing.assert_allclose(value, ref, rtol=3e-3)

    def test_aligned_mean_and_ray(self):
        design = np.loadtxt(PILOT / "aligned/ellipsoids.csv", delimiter=",", skiprows=1)
        means = objective(
            design, cylinder(2, 12, 5), n=64, nf=22, eta=0.65, improved=True
        )
        np.testing.assert_allclose(means, [-0.001751897, -0.000123266], rtol=0.01)
        points, weights = whole_ray(48)
        totals = weights @ stress(geometry(design), points, n=32, nf=20, improved=True)
        self.assertGreater(totals.min(), 0)
        self.assertAlmostEqual(*totals, delta=2e-8)
