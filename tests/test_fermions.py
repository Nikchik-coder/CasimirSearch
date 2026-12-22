import unittest
from math import pi

import numpy as np

from casimir_search.fermions import landau as la
from casimir_search.fermions.tubes import return_flux


class DiracTests(unittest.TestCase):
    def test_free_massless_twists(self):
        periodic, anti = la.determinant([[0, 0, 1e-10, 0], [0, 0, 0, 0.5]])[:, 0]
        self.assertAlmostEqual(periodic[0], 2 * pi**2 / 45)
        self.assertAlmostEqual(anti[1], -7 * pi**2 / 180)
        self.assertAlmostEqual(anti[2], 3 * anti[1])
        self.assertAlmostEqual(anti[3], -anti[1])

    def test_bath(self):
        bath = la.determinant([[0, 0, 1, 0.5]])[0, 1]
        self.assertAlmostEqual(bath[1], 7 * pi**2 / 60)
        self.assertAlmostEqual(bath[2], bath[3])

    def test_direct_landau(self):
        for b, m, a in [(4, 0, 0.25), (10, 1, 0.125), (80, 1, 0.5), (400, 0.5, 0)]:
            v = la.determinant([[b, m, 0, a]], 0.05)[0, 0]
            np.testing.assert_allclose(
                v, la.independent(b, m, a), rtol=1e-10, atol=1e-11
            )

    def test_mmp_limit(self):
        b = 1e4
        rho, pz, pt = la.determinant([[b, 0, 0, 0.5]])[0, 0, 1:4]
        self.assertAlmostEqual(rho * 2 * pi / b, -pi / 6)
        self.assertAlmostEqual(pz, rho)
        self.assertAlmostEqual(pt, 0.0)

    def test_pressure_derivatives(self):
        b, m, t, a = 2, 1.2, 0.15, 0.25

        def f(z=1, area=1, temp=1):
            return (
                la.determinant([[b * z * z / area, m * z, t * z * temp, a]])[0, 0, 0]
                * area
                / z**3
            )

        free, rho, pz, pt, _ = la.determinant([[b, m, t, a]])[0, 0]
        eps = 1e-5
        for key, target in [("z", pz), ("area", pt), ("temp", rho - free)]:
            self.assertAlmostEqual(
                (f(**{key: 1 - eps}) - f(**{key: 1 + eps})) / (2 * eps), target
            )

    def test_flux_cost(self):
        exact, numeric, vac = return_flux(1, 20, 0.001 * la.B_CRIT, 128)
        self.assertAlmostEqual(exact / numeric, 1)
        self.assertLess(vac, 0)
        self.assertGreater(vac + exact, 0)


class FlatTests(unittest.TestCase):
    def test_axial_boost(self):
        from casimir_search.fermions.flat import response

        straight = response("straight", 8, 1, 1)
        self.assertEqual(straight["field_Nz_J_m3"], 0)
        self.assertEqual(straight["sea_Nz_J_m3"], 0)
        self.assertLess(straight["sea_J"], 0)

    def test_transverse(self):
        from scipy.constants import mu_0

        from casimir_search.fermions.flat import response

        torus = response("torus", 12, 5, 1)
        self.assertAlmostEqual(torus["field_Nz_J_m3"] * mu_0, 1)
        self.assertGreater(torus["field_Nz_J_m3"] + torus["sea_Nz_J_m3"], 0)

    def test_strain(self):
        from scipy.constants import alpha, mu_0
        from scipy.integrate import quad_vec

        from casimir_search.fermions.flat import response, spectrum

        s, z2, p, t = spectrum("finite", 7)

        def sea(stretch):
            k2 = s - z2 + z2 / stretch**2
            field = stretch * (p - t) + t / stretch

            def kernel(x):
                u = x * (1 - x)
                return u * np.sum(field * np.log1p(u * k2))

            return -alpha / (pi * mu_0) * quad_vec(kernel, 0, 1)[0]

        eps = 1.0e-5
        target = sea(1) - (sea(1 + eps) - sea(1 - eps)) / (2 * eps)
        measured = response("finite", 7, 1, 1)["sea_Nz_J_m3"]
        self.assertAlmostEqual(measured / target, 1)
