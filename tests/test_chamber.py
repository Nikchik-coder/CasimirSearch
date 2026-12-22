import unittest

import numpy as np
from scipy.constants import c, hbar, k

from casimir_search.em.chamber import at, clipped, field, integrals, project
from casimir_search.em.radial_medium import medium


class ChamberTest(unittest.TestCase):
    def test_series(self):
        D = 600
        L = D * 1e-9
        r = np.array([0.03, 0.22, 0.46])
        s = field(D, 42, 270, 30, 58)
        E, M, u, p, v, _nr, _nt = at(s, r)
        expected = medium(
            0, 0.5, r / 2, L, "Al", 30, 10, 58, temperature=270, film=42e-9
        )[0]
        expected += (
            np.array([[1], [1 / 3], [1 / 3]])
            * np.pi**2
            / 15
            * (k * 270 * L / (hbar * c)) ** 4
        )
        np.testing.assert_allclose([u, p, v], expected * hbar * c / L**4, atol=2e-10)
        np.testing.assert_allclose(E + M, u)
        data = integrals(s, 0.5)
        self.assertAlmostEqual(data["signed"], data["positive"] - data["negative"])
        self.assertAlmostEqual(
            4 * data["signed"] / 3, data["null_positive"] - data["null_negative"]
        )

    def test_direction(self):
        r, t = np.array([1.0, -1.0, -2.0, 1.0]), np.array([-2.0, 2.0, -2.0, 1.0])
        x = (np.arange(10000) + 0.5) / 10000
        expected = np.maximum(0, -t - (r - t) * x[:, None] ** 2).mean(0)
        np.testing.assert_allclose(clipped(r, t), expected, atol=1e-8)

    def test_weights(self):
        data = integrals(
            np.array([[1], [-2], [-1], [-1 / 3], [-1 / 3], [-4 / 3], [-4 / 3]]), 0.4
        )
        scores = [project(500, 50, 50, data, l) for l in ("FCC", "HCP", "BCC")]
        self.assertEqual(scores[0], scores[1])
        self.assertAlmostEqual(scores[0]["specific"], scores[2]["specific"])
        self.assertGreater(scores[0]["energy"], scores[2]["energy"])

    def test_longitudinal_limit(self):
        from functools import partial

        from casimir_search.em.aluminum import evaporated, hard_wall, sapphire

        a = field(500, 25, 300, 18, 40)
        b = field(500, 25, 300, 18, 40, longitudinal=partial(hard_wall, beta=1.5e3))
        np.testing.assert_allclose(at(a, 0.3), at(b, 0.3), rtol=1e-4)
        self.assertTrue(np.all(sapphire(np.arange(5), 1e-6) > 1))
        z = np.arange(20.0)
        np.testing.assert_allclose(
            evaporated(37.5, 32)(z, 4e-7), evaporated(37.5, 64)(z, 4e-7), rtol=1e-8
        )
