import unittest
from math import pi

import numpy as np
from scipy.constants import c

from casimir_search.limits.scales import HC, reference
from casimir_search.limits.string import moment_increment, regulated_modes, string_state


class IntegratedTest(unittest.TestCase):
    def test_curvature_bracket_and_renormalization(self):
        x = np.linspace(1.0, 2.0, 101)
        f = 1.0 + pi / 12 / x**2
        expected = pi / 12
        for shift in (0, 6):
            result = moment_increment(x, f + shift, x * 0.001)
            self.assertLess(result.lower, expected)
            self.assertGreater(result.upper, expected)
            self.assertLess(result.upper - result.lower, 0.003)
            self.assertAlmostEqual(
                result.lower_sd_ceiling,
                np.sum(abs(np.diff(np.r_[0.0, x[:-1], 0.0])) * x * 0.001),
            )
        with self.assertRaises(ValueError):
            moment_increment(x, -f, x * 0)

    def test_virtual_work(self):
        r = 10.0
        for root in (False, True):

            def state(x, root=root):
                return string_state(x, 0.19, root=root)

            e, f, n = state(r)
            h = 1e-4
            self.assertAlmostEqual((state(r + h)[0] - state(r - h)[0]) / (2 * h), f, 10)
            self.assertAlmostEqual(e / r - f, n)
            self.assertLess(n, 0)
            self.assertGreater(e, 0)
        with self.assertRaises(ValueError):
            string_state(1.0, 0.19, root=True)

    def test_dirichlet_subtraction(self):
        a, b = [regulated_modes(e) + pi / 12 for e in (0.1, 0.05)]
        self.assertAlmostEqual(a / b, 4.0, places=2)
        self.assertLess(abs(regulated_modes(0.00625) + pi / 12), 1e-6)

    def test_same_length(self):
        r = 1.0e-9
        for f in (0, 1):
            ref = reference(r, bool(f), f)
            self.assertAlmostEqual(ref["rho_L4"], ref["rho_J_m3"] * r**4 / HC)
            self.assertAlmostEqual(
                ref["sector_mass_kg"] * c**2 / ref["E_negative_J"], -1
            )
            self.assertAlmostEqual(
                ref["N_segment_J_m2"] / ref["E_negative_J"] * r**2, -2 if f else -4
            )
        self.assertGreater(ref["E_field_J"], ref["E_negative_J"])


class PortableTest(unittest.TestCase):
    def test_report_contains_both_data_and_generator(self):
        import runpy
        from pathlib import Path
        from tempfile import TemporaryDirectory

        script = (
            Path(__file__).resolve().parents[1] / "scripts/campaigns/limits/report.py"
        )
        with TemporaryDirectory() as temp:
            path = Path(temp)
            for name in ("string", "matched", "bounds", "modes"):
                (path / f"{name}.csv").write_text(
                    "value\n</script>\n", encoding="utf-8"
                )
            runpy.run_path(str(script))["build"](path)
            html = (path / "report.html").read_text(encoding="utf-8")
            self.assertNotIn("__DATA__", html)
            self.assertEqual(html.count("</script>"), 1)
            self.assertIn("function draw()", html)
