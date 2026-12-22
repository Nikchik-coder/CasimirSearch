"""Shape and connectivity tests for the implicit-surface prototype."""

import unittest

import numpy as np

from casimir_search.em.basis import rwg
from casimir_search.em.levelset import LevelSet


def euler(body):
    faces = body.triangles
    return len(np.unique(faces.reshape(-1, 3), axis=0)) - len(faces) // 2


class ImplicitTests(unittest.TestCase):
    def test_pierce_and_change_components(self):
        outer = LevelSet.sample(lambda x, y, z: x * x + y * y + z * z - 0.621, 1.0, 14)
        bore = LevelSet.sample(lambda x, y, z: x * x + y * y - 0.09, 1.0, 14)
        ring = outer.combine(bore, "difference").surfaces()
        self.assertEqual(len(ring), 1)
        self.assertEqual(euler(ring[0]), 0)
        self.assertEqual(rwg(ring).divergence.shape[1], 3 * len(ring[0].triangles) // 2)
        nested = outer.combine(outer.perturb(0.5), "difference").surfaces()
        self.assertEqual(list(map(euler, nested)), [2, 2])
        self.assertEqual(outer.perturb(2.0).surfaces(), [])

    def test_disconnected_and_invalid(self):
        def ball(x0):
            return LevelSet.sample(
                lambda x, y, z: (x - x0) ** 2 + y * y + z * z - 0.105, 1.0, 12
            )

        a, b = ball(-0.5), ball(0.5)
        self.assertEqual(len(a.combine(b, "union").surfaces()), 2)
        self.assertEqual(a.combine(b, "intersection").surfaces(), [])
        with self.assertRaisesRegex(ValueError, "budget"):
            a.surfaces(max_faces=10)
        with self.assertRaisesRegex(ValueError, "boundary"):
            a.perturb(-1.0).surfaces()
        with self.assertRaisesRegex(ValueError, "node"):
            LevelSet.sample(lambda x, y, z: x, 1.0, 4).surfaces()
