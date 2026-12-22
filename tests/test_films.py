import unittest

import numpy as np
from scipy.constants import c, e, hbar, k

from casimir_search.em.films import METALS, reflect, stress


class Plates(unittest.TestCase):
    def test_perfect(self):
        r = stress(1e-6, "PEC")
        self.assertAlmostEqual(r["center"], -(np.pi**2) / 720, places=12)
        self.assertAlmostEqual(r["mean"], r["net_load"] / 3, places=12)
        self.assertAlmostEqual(r["null_x"], 0, places=12)
        self.assertAlmostEqual(r["null_z"], 4 * r["mean"])

    def test_known_sign_change(self):
        wp, f, *_ = METALS["Au"]
        scale = hbar * c / (e * wp * np.sqrt(f))
        self.assertLess(stress(200 * scale, "plasma")["center"], 0)
        self.assertGreater(stress(50 * scale, "plasma")["center"], 0)

    def test_drude_zero_mode(self):
        rs, rp = reflect(np.array([1.0]), np.zeros(1), 5e-6, "Drude")
        self.assertEqual((float(rs[0]), float(rp[0])), (0.0, 1.0))
        from scipy.special import zeta

        a = 1e-4
        expected = -zeta(3) * k * 300 * a / (8 * np.pi * hbar * c)
        self.assertAlmostEqual(stress(a, "Drude", 300)["net_load"], expected, places=11)
        self.assertAlmostEqual(
            stress(a, "PEC", 300)["net_load"], 2 * expected, places=11
        )

    def test_film_limit(self):
        for m in METALS:
            r = stress(1e-6, m, 300)
            self.assertAlmostEqual(
                r["mean"], stress(1e-6, m, 300, 1.0e-4)["mean"], places=9
            )
            self.assertLess(
                abs(stress(1e-6, m, 0, 5e-9)["net_load"]),
                abs(stress(1e-6, m)["net_load"]),
            )
            self.assertAlmostEqual(r["total_mean"], 2 * r["px"] + r["pz"])
