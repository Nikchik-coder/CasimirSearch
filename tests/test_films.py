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


class SphericalTransfer(unittest.TestCase):
    def test_reflection_limits(self):
        from casimir_search.em.radial_medium import medium
        from casimir_search.em.radial_stress import response

        r = [0.57, 0.62]
        self.assertFalse(medium(0.2, 1, r, 1e-6, "vacuum", 20, 32, 40).any())
        u = medium(0.2, 1, r, 1e-6, "PEC", 40, 100, 60)
        z = response(0.2, 1, r, 40, 100, 60)
        np.testing.assert_allclose(u[1], z[:3].sum(0), atol=2e-11)
        np.testing.assert_allclose(u[0], z[0], atol=2e-11)
        np.testing.assert_allclose(
            u[0], medium(0, 1, r, 1e-6, "PEC", 40, 100, 60)[1], atol=2e-11
        )

    def test_static_mode(self):
        from casimir_search.em.radial_medium import medium

        # With theta >> cutoff only the primed static term survives.
        def induced(m, T):
            return medium(0.2, 1.0, [0.5], 1.0e-3, m, 45, 10, 40, temperature=T)

        np.testing.assert_allclose(induced("Au", 300), induced("Ag", 300))
        np.testing.assert_allclose(induced("Drude", 600), 2 * induced("Drude", 300))
        self.assertFalse(induced("vacuum", 300).any())
