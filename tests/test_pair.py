import unittest

import numpy as np

from casimir_search.em.deformations import designs, family
from casimir_search.em.design import area_rule, spline_pair, verify_contact
from casimir_search.em.integrate import integrate
from casimir_search.em.matched import matched_controls
from casimir_search.em.mesh import Surface, spline_surface, square
from casimir_search.em.mirror import integrate_mirror
from casimir_search.em.pair import integrate_pair
from casimir_search.em.panels import PanelRule
from casimir_search.em.solver import solve


class DesignTests(unittest.TestCase):
    def test_independent_heights_and_area(self):
        h = np.arange(50).reshape(2, 5, 5) * 0.004
        pair = spline_pair(h)
        for sheet in pair:
            self.assertAlmostEqual(
                area_rule(sheet.profile, 32)(sheet.width), 9, places=10
            )
        before = [sheet.mesh(6, 0).triangles for sheet in pair]
        for j in range(50):
            varied = h.copy()
            varied.flat[j] += 0.02
            changed = [sheet.mesh(6, 0).triangles for sheet in spline_pair(varied)]
            idx = j // 25
            np.testing.assert_array_equal(changed[1 - idx], before[1 - idx])
            self.assertGreater(np.max(abs(changed[idx] - before[idx])), 1e-5)
        with self.assertRaises(ValueError):
            spline_pair(h - 0.01)
        with self.assertRaises(ValueError):
            spline_pair(h + 0.2)
        with self.assertRaises(ValueError):
            verify_contact([s.mesh(6, 0) for s in pair])

    def test_fixed_comparisons_and_phase_two_controls(self):
        cases = designs()
        self.assertEqual(len(cases), 37)
        for pair in cases.values():
            verify_contact([s.mesh(16, 1.6) for s in pair])
        for name, rise in (("flat", 0), ("paraboloids-30", 0.3)):
            for s, c in zip(cases[name], matched_controls(rise)):
                np.testing.assert_allclose(
                    s.mesh(12, 1.6).triangles,
                    spline_surface(c, 12, grading=1.6).triangles,
                    atol=2e-14,
                )
        rim, wave = family("rim", 0.3)[0], family("wave2", 0.3)[0]
        self.assertFalse(rim.evaluate(np.linspace(0.25, 0.75, 9)).any())
        np.testing.assert_allclose(
            wave.evaluate(np.linspace(0, 1, 5))[:, 0], [0, 0.3, 0, 0.3, 0], atol=1e-15
        )


class PairTests(unittest.TestCase):
    probes = np.array([[0.09, 0.13, -0.04], [-0.13, 0.14, 0.08], [0.09, 0.11, 0.11]])

    def test_rectangular_cross_block_and_reflection(self):
        a, b = designs()["offset-30"]
        pair = [a.mesh(4, 0), b.mesh(5, 0.8)]
        kwargs = {"order": 12, "panels": PanelRule(4, near=0.75), "probe_degree": 5}
        ref = integrate(pair, self.probes, **kwargs)
        for bodies in (pair, pair[::-1]):
            test = integrate_pair(bodies, self.probes, batch=2, **kwargs)
            self.assertEqual(test.edges, ref.edges)
            for attr in ("tensor", "electric", "magnetic"):
                np.testing.assert_allclose(
                    getattr(test, attr), getattr(ref, attr), atol=2e-12
                )
        for normal in np.eye(3):
            signs = 1 - 2 * normal
            mirror = [Surface(body.triangles * signs) for body in pair]
            transformed = integrate_pair(mirror, self.probes * signs, **kwargs)
            r = np.diag(np.r_[1, signs])
            np.testing.assert_allclose(
                transformed.tensor, r @ ref.tensor @ r, atol=2e-12, rtol=0
            )

    def test_mirror_agreement_and_near_pair_guard(self):
        pair = [s.mesh(4, 0) for s in designs()["paraboloids-30"]]
        kwargs = {"order": 12, "panels": PanelRule(4), "probe_degree": 5}
        result = integrate_pair(pair, self.probes, **kwargs)
        ref = integrate_mirror(pair, self.probes, **kwargs)
        np.testing.assert_allclose(result.tensor, ref.tensor, atol=2e-12)
        with self.assertRaisesRegex(ValueError, "Cross-gap"):
            integrate_pair(pair, self.probes, panels=PanelRule(near=1.5))
        with self.assertRaises(ValueError):
            integrate_pair([square(1, 1, 2)], self.probes)

    def test_force_balance_and_local_momentum_conservation(self):
        pair = [s.mesh(4, 0) for s in designs()["offset-30"]]
        sol = solve(pair, self.probes, order=12)
        np.testing.assert_allclose(sol.forces.sum(0), 0, atol=1e-14)
        # Central difference of div T in a charge-free neighborhood.
        residuals = []
        step = 1e-4
        for degree in (5, 8):
            probes = self.probes[0] + step * np.vstack([np.eye(3), -np.eye(3)])
            t = integrate_pair(
                pair, probes, order=24, panels=PanelRule(5), probe_degree=degree
            ).tensor
            div = np.einsum("iij->j", (t[:3, 1:, 1:] - t[3:, 1:, 1:]) / (2 * step))
            residuals.append(np.linalg.norm(div))
        self.assertLess(residuals[1], residuals[0] * 0.05)
        self.assertLess(residuals[1], 0.0004)


class CorrugationTests(unittest.TestCase):
    def test_long_wavelength_limit(self):
        from casimir_search.em.corrugation import cross_amplitude, periodic_coefficients

        self.assertAlmostEqual(cross_amplitude(0.005), np.pi**2 / 120, delta=0.00002)
        self.assertAlmostEqual(
            cross_amplitude(1 / 3), cross_amplitude(1 / 3, 240), places=12
        )
        energy, force = periodic_coefficients(1.0, 3.0)
        self.assertGreater(energy, 0)
        h = 0.0001
        self.assertAlmostEqual(
            (
                periodic_coefficients(1 - h, 3.0)[0]
                - periodic_coefficients(1 + h, 3.0)[0]
            )
            / (2 * h),
            force,
            places=6,
        )
