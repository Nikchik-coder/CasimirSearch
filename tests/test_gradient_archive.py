import csv
import importlib.util
import json
import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.special import iv, ivp, kv, kvp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/electromagnetic/gradient-01"
spec = importlib.util.spec_from_file_location(
    "proof", ROOT / "scripts/campaigns/electromagnetic/controls/certificate.py"
)
proof = importlib.util.module_from_spec(spec)
spec.loader.exec_module(proof)


def direct(l, x, p, q):
    # Independent evaluation with unscaled Bessel functions and the radial jump.
    def at(y):
        n = l + 0.5
        a = np.sqrt(np.pi * y / 2)
        b = np.sqrt(2 * y / np.pi)
        return (
            a * iv(n, y),
            a * (ivp(n, y) + iv(n, y) / (2 * y)),
            b * kv(n, y),
            b * (kvp(n, y) + kv(n, y) / (2 * y)),
        )

    s, d, e, f = at(x)
    su, du, eu, fu = at(p * x)
    sv, dv, ev, fv = at(q * x)

    def term(a, b):
        F = (f - b * d) ** 2 + (l * (l + 1) / x**2 - 1) * (e - b * s) ** 2
        return -x * (2 * l + 1) * a * F / (1 - a * b)

    return term(su / eu, ev / sv) + term(du / fu, fv / dv)


class SignCertificate(unittest.TestCase):
    def test_normalization_and_radius_derivative(self):
        for l in (1, 2, 4, 7):
            for x in (0.125, 1.0, 3.0, 7.0):
                p, q = 0.125, 1.875
                a, b = proof.box(
                    l,
                    *[
                        proof.Interval(int(z * proof.B), int(z * proof.B))
                        for z in (x, p, q)
                    ],
                )

                def term(p, l=l, x=x, q=q):
                    return direct(l, x, p, q)

                np.testing.assert_allclose(
                    term(p) / p**3,
                    (a.hi + a.lo) / (2 * proof.B),
                    rtol=3e-11,
                    atol=2e-15,
                )
                dx = 1e-6
                slope = (term(p + dx) - term(p - dx)) / (2 * dx * p**2)
                np.testing.assert_allclose(
                    slope, (b.hi + b.lo) / (2 * proof.B), rtol=1e-7, atol=1e-13
                )

    def test_integer_margins_and_tails(self):
        with (OUT / "proof.csv").open() as f:
            a = [[int(x) for x in row] for row in list(csv.reader(f))[1:]]
        self.assertEqual(
            [row[:4] for row in a],
            [[l, i, i + 1, 4] for i in range(4) for l in range(1, 8)],
        )
        self.assertLess(proof.tails(), Fraction(14285, 10**6))
        for i in range(4):
            for j, limit in [(4, Fraction(267, 100)), (6, Fraction(796, 100))]:
                self.assertGreater(
                    Fraction(sum(r[j] for r in a if r[1] == i), proof.B)
                    - proof.tails(),
                    limit,
                )


class ArchiveTests(unittest.TestCase):
    def test_sphere_and_concentric_checks(self):
        a = np.genfromtxt(OUT / "ball.csv", names=True, delimiter=",")[-1]
        self.assertAlmostEqual(a["slope"], 4.655595583, places=8)
        self.assertAlmostEqual(a["R"] * a["slope"], -a["U"] - 3 * a["rho"])
        data = json.loads((OUT / "manifest.json").read_text())
        rows = {r["key"]: r for r in data["gradient-01"]["records"]}

        def mean(key):
            return rows[key]["E"] + rows[key]["B"]

        for label in ("hollow12", "hollow18", "panel2", "panel3"):
            base = mean(label + "-0.0")
            self.assertLess(base, mean(label + "-0.025"))
            self.assertLess(mean(label + "-0.049"), mean(label + "-0.05"))
            self.assertAlmostEqual(
                mean(label + "-0.05") - base, 0.0029255445, delta=0.00009
            )
        self.assertAlmostEqual(rows["hollow18-0.05"]["inner"], -0.178, delta=0.001)
        self.assertAlmostEqual(rows["ball-22"]["slope"], a["slope"], delta=0.0005)

    def test_signed_maps_and_caps(self):
        with (OUT / "maps.csv").open() as f:
            table = list(csv.DictReader(f))
        self.assertEqual(len(table), 11)
        for row in table:
            with np.load(OUT / f"current-{row['target']}-18.npz") as f:
                self.assertTrue((f["grad"][:, 0] < 0).all())
                obs = f["grad"].sum(1)
                self.assertGreater(obs.min(), 0)
                self.assertAlmostEqual(float(f["area"] @ obs), float(row["sum_18"]))
        with (OUT / "caps.csv").open() as f:
            data = [r for r in csv.DictReader(f) if r["direct"]]
        self.assertEqual(len(data), 98)
        err = np.array(
            [float(r["current-cube30-18"]) / float(r["direct"]) - 1 for r in data]
        )
        self.assertLess(np.abs(err).max(), 0.055)
        self.assertLess(np.abs(err).mean(), 0.008)

    def test_operator_bounds(self):
        for backend in ("mesh", "dual"):
            f = np.genfromtxt(OUT / f"{backend}-6.csv", names=True, delimiter=",")
            self.assertGreater(f["spectral"].sum() - f["old"].sum(), 0.59)
            self.assertTrue(np.all(f["spectral"] >= f["pointwise"] - 1e-12))
            self.assertTrue(np.all(f["spectral"] < f["E"] + f["B"] + 1e-12))
