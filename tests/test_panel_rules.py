"""Normalization, singular-kernel and field checks independent of a device."""

import unittest

import numpy as np

from casimir_search.em.basis import rwg
from casimir_search.em.green import VacuumKernel
from casimir_search.em.integrate import integrate
from casimir_search.em.mesh import Surface, square
from casimir_search.em.panels import PanelRule, pair_rule, panel_pairs
from casimir_search.em.sampling import composite_sampling, probe_sampling


class PanelTests(unittest.TestCase):
    def test_constant_and_polynomial_moments(self):
        for common in range(4):
            q, w = pair_rule(common, 6)
            np.testing.assert_allclose(w.sum(0), 1.0, atol=1e-12)
            # Integrate squared separation over unit right triangles sharing
            # 1, 2 or 3 vertices. The exact mean is the sum of variances
            # about each centroid and the squared centroid distance.
            a = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], float)
            b = np.array([[1, 1, 1], [0, 1, 1], [-1, 0, 1]], float)
            b[:common] = a[:common]
            v = np.array(
                [a[0] - b[0], a[1] - a[0], a[2] - a[0], b[0] - b[1], b[0] - b[2]]
            )
            dist2 = np.sum((v.T @ q) ** 2, axis=0)
            analytic = np.sum((a.mean(0) - b.mean(0)) ** 2) + sum(
                np.var(x, axis=0).sum() / 4 for x in (a, b)
            )
            self.assertAlmostEqual(dist2 @ w.sum(1) / 9, analytic, places=12)

    def test_static_triangular_self(self):
        # The mean of 1/r on two copies of a unit right triangle follows
        # by integrating over the six sectors of its difference hexagon.
        s = square(1, 0, 1)
        basis = rwg([s])
        kernel = VacuumKernel(s.triangles, basis.points, panels=PanelRule(12))
        block = kernel.evaluate(1e-10)[:3, :3]
        exact = 4 / 3 * (2 + np.sqrt(2)) * np.arcsinh(1)
        self.assertAlmostEqual(block.mean() * 4 * np.pi, exact, places=7)

    def test_all_pairs_exactly_once(self):
        faces = square(2, 0, 3).triangles
        pairs = set()
        for common, i, j in panel_pairs(faces, 1, 3.0):
            for a, b in zip(i, j):
                pair = (a[0] // 3, b[0] // 3)
                self.assertNotIn(pair, pairs)
                pairs.add(pair)
                nodes = faces.reshape(-1, 3)
                np.testing.assert_array_equal(nodes[a[:common]], nodes[b[:common]])
                self.assertEqual(
                    len(set(map(tuple, nodes[a])) & set(map(tuple, nodes[b]))), common
                )
        self.assertEqual(len(pairs), len(faces) * (len(faces) + 1) // 2)

    def test_probe_cubature(self):
        s = square(1, 0, 1)
        host = rwg([s])
        for degree in (2, 5, 8):
            sample = probe_sampling(host, s.triangles, degree)
            n = len(sample.points) // 2
            weights = sample.divergence[:n, 0].toarray().ravel()
            weights *= np.sign(weights[0])
            p = sample.points[:n] + 0.5
            for i in range(degree + 1):
                for j in range(degree + 1 - i):
                    # First triangle has 0 <= y <= x <= 1.
                    self.assertAlmostEqual(
                        weights @ (p[:, 0] ** i * p[:, 1] ** j),
                        2 / ((j + 1) * (i + j + 2)),
                        places=12,
                    )

    def test_compose_and_preserve_unknowns(self):
        s = square(1, 0, 2)
        basis = rwg([s])
        fine, triangles = composite_sampling(basis, s.triangles, 2)
        self.assertEqual(len(triangles), 128)
        self.assertEqual(fine.divergence.shape[1], basis.divergence.shape[1])
        for a, b in zip(fine.components, basis.components):
            np.testing.assert_allclose(a.sum(0), b.sum(0), atol=1e-14)
        expected = ((np.eye(3) / 2 + 1 / 6) @ triangles).reshape(-1, 3)
        np.testing.assert_allclose(fine.points, expected, atol=1e-14)

    def test_reciprocity_and_winding(self):
        s = square(2, 0.5, 2)
        p = [[0.08, 0.04, 0]]
        options = {
            "order": 12,
            "cutoff": 20,
            "panels": PanelRule(7, near=2.0),
            "probe_degree": 8,
        }
        original = integrate([s], p, **options)
        changed = Surface(s.triangles[::-1, ::-1])
        permuted = integrate([changed], p, **options)
        self.assertEqual(original.edges, permuted.edges)
        np.testing.assert_allclose(original.tensor, permuted.tensor, atol=1e-8)
