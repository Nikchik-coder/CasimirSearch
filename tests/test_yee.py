"""Cross-check the tensor-product implementation against a full 3D Maxwell inverse."""

import unittest
from functools import reduce

import numpy as np

from casimir_search.em.yee import (
    Block,
    Heat,
    Rectangle,
    coupling,
    difference,
    grid,
    heat_nodes,
    wall_blocks,
)


class MaxwellTests(unittest.TestCase):
    def test_explicit_curl(self):
        x = np.array([-2.0, -0.8, 0.2, 0.9])
        k = 1.37
        t, dt = heat_nodes(k)
        heat = [Heat(x, 4, t, [0.0], np) for _ in range(3)]
        d, _, _ = difference(x, 4)
        a, b, c = [
            reduce(np.kron, [d if j == i else np.eye(4) for j in range(3)])
            for i in range(3)
        ]
        z = np.zeros_like(a)
        curl = np.block([[z, -c, b], [c, z, -a], [-b, a, z]])
        electric = k * k * np.linalg.inv(curl.T @ curl + k * k * np.eye(len(curl)))
        blocks = [Block(i, (slice(0, 4),) * 3) for i in range(3)]
        w = dt * np.exp(-k * k * t)
        for magnetic, target in [(False, electric), (True, curl @ electric / k)]:
            for i, left in enumerate(blocks):
                for j, right in enumerate(blocks):
                    got = coupling(heat, left, right, k, w, magnetic)
                    np.testing.assert_allclose(
                        got,
                        target[64 * i : 64 * (i + 1), 64 * j : 64 * (j + 1)],
                        atol=3e-12,
                    )

    def test_grid_conforms(self):
        faces = [
            Rectangle((-0.5, -0.5, 0.5), (0.5, 0.5, 0.5)),
            Rectangle((0.5, -0.5, -0.49), (0.5, 0.5, 0.49)),
        ]
        xyz = list(grid(faces, 10, 6))
        self.assertAlmostEqual(np.diff(xyz[2]).min(), 0.01)
        self.assertEqual(len(list(wall_blocks(faces, xyz))), 4)
        with self.assertRaises(ValueError):
            Rectangle((0, 0, 0), (1, 1, 1))

    def test_weld(self):
        from casimir_search.em.yee import independent_edges, volume

        faces = [
            Rectangle((-0.5, -0.5, 0.5), (0.5, 0.5, 0.5)),
            Rectangle((0.5, -0.5, -0.5), (0.5, 0.5, 0.5)),
        ]
        axes = list(grid(faces, 4, 6))
        blocks = list(wall_blocks(faces, axes))
        self.assertEqual(
            len(independent_edges(blocks)), sum(b.size for b in blocks) - 4
        )
        t, info = volume(faces, 0.3, 2, 4, 6, 5, 20)
        self.assertTrue(np.isfinite(t).all())
        self.assertEqual(t.shape, (8, 4, 4))
        self.assertEqual(info["edges"], 76)

    def test_nodes_resolve_inverse(self):
        t, w = heat_nodes(0.02)
        s = np.geomspace(0.02**2, 1e9, 200)
        np.testing.assert_allclose(
            s * (np.exp(-s[:, None] * t) @ w), 1, atol=5e-12, rtol=0
        )

    def test_removal_keeps_identical_grid(self):
        from casimir_search.em.yee import volume

        faces = [
            Rectangle((-0.5, -0.5, 0.5), (0.5, 0.5, 0.5)),
            Rectangle((-0.4, -0.4, -0.5), (0.4, 0.4, -0.5)),
        ]
        a, x = volume(faces, 0.3, 2, 4, 6, 6, 20, mask=1)
        b, y = volume(faces, 0.3, 2, 4, 6, 6, 20, mask=3)
        self.assertEqual(x["shape"], y["shape"])
        self.assertLess(x["edges"], y["edges"])
        self.assertFalse(np.allclose(a, b))

    def test_selective_grading(self):
        faces = [
            Rectangle((-0.5, -0.5, 0.5), (0.5, 0.5, 0.5)),
            Rectangle((0.5, -0.5, -0.49), (0.5, 0.5, 0.49)),
        ]
        xyz = list(grid(faces, 18, 8, edge=0.003))
        self.assertTrue(all(np.all(np.diff(x) > 0) for x in xyz))
        self.assertGreater(np.sum((xyz[2] > 0.49) & (xyz[2] < 0.5)), 0)
