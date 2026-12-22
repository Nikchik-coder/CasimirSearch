"""Contract checks for the Euclidean vector multiplier and its two inputs."""

import unittest

import numpy as np

from casimir_search.em.multiplier import cross, norm
from casimir_search.em.sources import traces


class MultiplierTests(unittest.TestCase):
    def test_incident_traces(self):
        points = np.array([[0.2, -0.4, 0.6], [0.5, 0.1, -0.2]])
        origin = np.zeros((1, 3))
        for y in points:
            r = np.linalg.norm(y)
            u = y / r
            for k, lam in [(3.0, 3.0), (2.0, 3.0)]:
                v = lam * r
                ratio = (
                    k
                    * r
                    * (1 + v)
                    * np.exp(-(lam - k) * r)
                    / (1 + k * r + (k * r) ** 2)
                )
                phi = -ratio * np.cross(u, np.eye(3)).T
                a = traces(y[None], origin, k, np)[0, 0] / k
                b = traces(y[None], origin, lam, np, curl=True)[0, 0] / lam
                np.testing.assert_allclose(a @ phi, b, atol=2e-15)

    def test_block_norm(self):
        for v in (0.01, 0.1, 1, 2, 4, 10, 30):
            for c in (1.0, 0.95, 0.85, 0.7):
                t = (1 + v) * np.exp(-(1 - c) * v) / (1 + c * v + (c * v) ** 2)
                s = t * (
                    1
                    + v / (1 + v)
                    - (1 - c) * v
                    - (c * v + 2 * (c * v) ** 2) / (1 + c * v + (c * v) ** 2)
                )
                expected = norm(v) if c == 1 else cross(np.array([v]), c)[0]
                for radial in (t, s):
                    mat = np.zeros((18, 18))
                    grad = np.diag([t, t, radial])
                    rot = np.cross([0, 0, 1.0], np.eye(3)).T
                    for i, (curl, e) in enumerate(np.eye(18).reshape(18, 2, 3, 3)):
                        a = c * v * t * curl @ rot
                        for axis, g in zip(np.eye(3), grad, strict=True):
                            a += np.cross(axis, (e @ np.cross(g, np.eye(3)).T).T).T
                        mat[i] = np.r_[a.ravel(), (v * t * e @ rot).ravel()]
                    self.assertLessEqual(np.linalg.norm(mat, 2), expected + 1e-12)

    def test_monotonicity(self):
        z = norm(np.geomspace(0.001, 800.0, 100))
        self.assertTrue(np.all(np.diff(z) < 0))
        self.assertGreater(z[-1], 1.0)
        self.assertLess(z[0], 2.0)
