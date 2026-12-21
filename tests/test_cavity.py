"""Checks of the closed box reference that do not use the BEM field solver."""

import unittest

import numpy as np

from casimir_search.em.basis import rwg
from casimir_search.em.cavity import box_surface, image_density


def direct_images(p, sides, limit):
    """Truncate the real-space image lattice, with no heat integration."""
    n = np.arange(-limit, limit + 1)
    i = np.stack(np.meshgrid(n, n, n), axis=-1).reshape(-1, 3)
    r = 2 * i * sides
    r2 = np.sum(r**2, axis=1)
    total = -np.sum(r2[r2 > 0] ** -2)
    for axis in range(3):
        q = r + (sides + 2 * p) * (np.arange(3) != axis)
        q2 = np.sum(q**2, axis=1)
        total += np.sum((4 * q[:, axis] ** 2 / q2 - 1) / q2**2)
    return total / np.pi**2


class BoxTests(unittest.TestCase):
    def test_closed_mesh(self):
        for cells in (2, 3):
            s = box_surface(cells, (1, 2, 1.5))
            self.assertEqual(len(s.triangles), 12 * cells**2)
            self.assertEqual(rwg([s]).divergence.shape[1], 18 * cells**2)

    def test_direct_images(self):
        p = np.array([0.15, -0.125, 0.09])
        sides = np.array([1.0, 1.1, 1.3])
        target = image_density([p], sides)[0]
        errors = [abs(direct_images(p, sides, n) - target) for n in (9, 19)]
        self.assertLess(errors[1], errors[0] / 5)
        self.assertLess(errors[1], 5e-6)

    def test_scaling_symmetry_and_refinement(self):
        p = np.array([[0, 0, 0], [0.15, -0.1, 0.12]])
        base = image_density(p)
        np.testing.assert_allclose(
            image_density(-2 * p[:, ::-1], [2] * 3, order=72, terms=14) * 16,
            base,
            atol=1e-12,
            rtol=0,
        )
        self.assertAlmostEqual(base[0], -0.26962459, places=7)
        with self.assertRaises(ValueError):
            image_density([[0.0, 0.0, 0.5]])
