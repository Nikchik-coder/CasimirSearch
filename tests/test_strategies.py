import unittest

import numpy as np

from casimir_search.strategies import CMA, differential_trials, fold


class StrategyTests(unittest.TestCase):
    def test_reflection_and_de(self):
        np.testing.assert_allclose(fold([-3.2, 0, 1.3, 4.2]), [0.8, 0, 0.7, 0.2])
        rng = np.random.default_rng(413)
        pop = rng.random((20, 5))

        def loss(x):
            return ((x - 0.15) ** 2).sum(1)

        for _ in range(50):
            u = differential_trials(pop, loss(pop), rng)
            self.assertTrue(((u >= 0) & (u <= 1)).all())
            take = loss(u) < loss(pop)
            pop[take] = u[take]
        self.assertLess(loss(pop).min(), 1e-4)

    def test_cma_rotated_bowl(self):
        rng = np.random.default_rng(49)
        opt = np.arange(4) / 5
        a = rng.normal(size=(4, 4))
        search = CMA(np.full(4, 0.3), sigma=0.1)
        for _ in range(110):
            x = search.propose(rng)
            self.assertTrue(((x >= 0) & (x <= 1)).all())
            search.update((((x - opt) @ a) ** 2).sum(1))
        self.assertGreater(np.linalg.eigvalsh(search.cov).min(), 0.0)
        np.testing.assert_allclose(fold(search.center), opt, atol=0.002)
