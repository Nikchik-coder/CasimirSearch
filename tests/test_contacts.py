import unittest

import numpy as np

from casimir_search.em.contacts import DIMENSIONS, certificate, decode, holdout
from casimir_search.em.deformations import family


class ContactTests(unittest.TestCase):
    def test_domain_and_continuous_witnesses(self):
        rng = np.random.default_rng(42)
        for chart, n in DIMENSIONS.items():
            for x in [np.ones(n), np.zeros(n), *rng.random((16, n))]:
                h = decode(chart, x)
                sheets, proof = certificate(chart, h)
                for sheet in sheets:
                    t = sheet.mesh(32, 1.6).triangles
                    self.assertLessEqual(np.abs(t[:, :, :2]).max(), 1.5 + 1e-12)
                    self.assertGreaterEqual(abs(t[:, :, 2]).min(), 0.5 - 1e-12)
                    self.assertLessEqual(abs(t[:, :, 2]).max(), 0.8 + 1e-12)
                self.assertAlmostEqual(proof["gap"], 1)
            with self.assertRaises(ValueError):
                decode(chart, -np.ones(n))

    def test_holdout(self):
        trials = list(holdout())
        self.assertEqual(len({h.tobytes() for chart, h in trials}), 32)
        for chart, h in trials:
            certificate(chart, h)
            self.assertTrue(h[1].any())
            self.assertFalse(np.allclose(h[0], h[1]))

    def test_exact_pilot_and_bad_witness(self):
        x = np.zeros(9)
        x[4] = np.sqrt(0.03 / 0.3)
        h = decode("pocket", x)
        np.testing.assert_allclose(h, [p.heights for p in family("dent", 0.03)])
        h[1, 0, 0] = 0.01
        with self.assertRaises(ValueError):
            certificate("pocket", h)
