"""Backend-independent contracts for open channel observables."""

import unittest

import numpy as np

from casimir_search.em.bore import scores
from casimir_search.em.passage import Section, rule, solve
from casimir_search.em.ring_current import Panel, contour
from casimir_search.em.ring_tensor import source


class TestPassage(unittest.TestCase):
    def test_flux_and_no_body(self):
        for m in range(3):
            s = Section(np.linspace(0, 480, 19), m)
            np.testing.assert_allclose(s.H @ s.G, 0, atol=2e-12)
            np.testing.assert_allclose(s.Q.T @ s.Q, np.eye(len(s.val)), atol=2e-12)
            for count in (0, 1):
                f, t = solve(
                    s,
                    ([50, 100], [60, 80], [150, 190]),
                    6,
                    9,
                    count,
                    metal="vacuum",
                    axis_only=False,
                )
                np.testing.assert_allclose(f, 0, atol=5e-7)
                np.testing.assert_allclose(t, 0, atol=5e-7)

    def test_period_limit(self):
        s = Section(np.linspace(0, 480, 21), 1)
        p = ([20, 100, 100, 20], [60, 135, 135, 60], [200] * 4)
        limit, _ = solve(s, p, 5, 8, 0)
        finite, _ = solve(s, p, 5, 8, 21)
        np.testing.assert_allclose(finite[40:45], limit, atol=2e-6)

    def test_source_polarization(self):
        p = Panel(contour("sphere", 120, 58), 2, 18, np)
        V, G, C = p.assemble(1)
        for M in (V, G):
            np.testing.assert_allclose(M, M.T, atol=1e-12)
        np.testing.assert_allclose(C, -C.T, atol=1e-12)
        a, b = p.source(0.7, [0, 80])
        x = source(p, 0.7, [[0, 0], [0, 80]], 36)
        np.testing.assert_allclose(
            x,
            np.block([[a, -a, a * 0, -b, -b, a * 0], [b, -b, a * 0, -a, -a, a * 0]]),
            atol=1e-13,
        )

    def test_signed_sum(self):
        z = np.arange(-100, 101)
        f = abs(z) - 20.0
        s = scores(z, f, 120, [17, 23])
        self.assertAlmostEqual(s["longest"], 40.0)
        self.assertAlmostEqual(s["positive"] - s["negative"], s["path"] + 40)
        self.assertLess(s["local"], 0)
        self.assertGreater(s["complete"], 0)
        for t in (0, 4, 77, 300):
            k, w = rule(18, 16, t)
            self.assertTrue(np.all(k >= 0) and np.all(w > 0))
            self.assertAlmostEqual(
                sum(w), (np.ceil(16 / k[1]) - 0.5) * k[1] if t else 16
            )
