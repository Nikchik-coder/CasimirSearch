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

    def test_tilt_gradient_and_symmetry(self):
        from casimir_search.em.tangent import tangent_rows
        from casimir_search.em.yee import volume

        axes = [
            np.array([-2.0, -0.61, -0.50, 0.7]),
            np.array([-2.0, -0.5, -0.05, 0.5]),
            np.array([-2.0, -0.4, 0.1, 0.4]),
        ]
        rng = np.random.default_rng(16)
        potential = rng.normal(size=(2, 3, 3))
        data = []
        # Edge gradients as normalized Yee field coefficients.
        widths = [np.diff(np.r_[x, x[0] + 4]) for x in axes]
        dual = [(w + np.roll(w, 1)) / 2 for w in widths]
        for x in range(2):
            for d in (1, 2):
                block = np.diff(potential[x], axis=d - 1)
                for i, j in np.ndindex(block.shape):
                    f = dual[0][x + 1] * (dual[2][j + 1] if d == 1 else dual[1][i + 1])
                    data.append(
                        block[i, j] * np.sqrt(f / widths[d][1 + (i if d == 1 else j)])
                    )
        for i, j in np.ndindex(3, 3):
            data.append(
                (potential[1, i, j] - potential[0, i, j])
                * np.sqrt(dual[1][i + 1] * dual[2][j + 1] / widths[0][1])
            )
        for rev in (False, True):
            t = np.array([0.0, 0.45, 1.0])[:, None]
            if rev:
                t = 1 - t
            trace = potential[0] * (1 - t) + potential[1] * t
            expected = np.r_[
                np.diff(trace, axis=0).ravel(), np.diff(trace, axis=1).ravel()
            ]
            op = tangent_rows(axes, 4, (1, 1, 1), (2, 3, 3), rev)
            np.testing.assert_allclose(op @ data, expected, atol=1e-14)
        faces = [Rectangle((d, -0.5, -0.4), (d, 0.5, 0.4)) for d in (-0.6, -0.5)]
        a, _ = volume(faces, 0.3, 2, 4, 10, 6, 20, tilt=1)
        b, _ = volume(faces, 0.3, 2, 4, 10, 6, 20, tilt=-1)
        self.assertAlmostEqual(a.mean(0)[0, 0], b.mean(0)[0, 0], places=11)
