"""Independent dimensional, polarization, sampling and causality checks."""

import csv
import unittest
from pathlib import Path

import numpy as np
from scipy.constants import alpha, c, hbar
from scipy.integrate import quad

from casimir_search.em.observables import infinite_plates, null_stress
from casimir_search.em.optics import (
    INDEX,
    REDUCED,
    fixed_window,
    phase_time,
    polarized,
    segment,
    segment_bound,
)
from casimir_search.em.pulse import TIME_FS, detour, guide_tail, pulse


class OpticsTests(unittest.TestCase):
    def test_scharnhorst(self):
        for d in (4e-8, 1e-6):
            shift = null_stress(infinite_plates(d)) * hbar * c * INDEX
            self.assertAlmostEqual(
                shift / (-11 * np.pi**2 * alpha**2 / 8100 * (REDUCED / d) ** 4), 1
            )
            self.assertAlmostEqual(
                phase_time(shift / INDEX * d * 1e9) / (shift * d / c), 1
            )
            self.assertEqual(null_stress(infinite_plates(d), (1, 0, 0)), 0)
        self.assertEqual(phase_time(0), 0)

    def test_transverse_average(self):
        a = np.array([[4.0, 2], [2, -1.0]])
        b = np.array([[-7.0, 1], [1, -1.0]])
        ev = polarized(a, b)
        self.assertAlmostEqual(ev.mean() / INDEX, np.trace(a + b))
        self.assertGreater(np.ptp(ev), 0)
        self.assertAlmostEqual(np.ptp(polarized(np.eye(2), np.eye(2))) / INDEX, 0)

    def test_choose_endpoints(self):
        z = np.linspace(-4, 4, 801)
        a, b, v = segment(z, z * z - 1, 8)
        self.assertAlmostEqual(a, -1)
        self.assertAlmostEqual(b, 1)
        self.assertAlmostEqual(v, 4 / 3)
        x, m = fixed_window(z, z * z - 1, 8, 1)
        self.assertAlmostEqual(x, -0.5, places=5)
        self.assertAlmostEqual(m, -11 / 12)
        self.assertEqual(segment(z, z**2, 8)[2], 0)
        self.assertEqual(fixed_window(z, np.ones_like(z), 8, 8), (-4, 8))

    def test_dyadic_partition(self):
        def integrand(t):
            a = np.pi / 2 * (3 * t * t - 2 * t**3)
            return (
                3 * np.pi * (1 - 2 * t) * np.cos(a)
                - (3 * np.pi * t * (1 - t)) ** 2 * np.sin(a)
            ) ** 2

        J = quad(integrand, 0, 1)[0]
        self.assertAlmostEqual(J, (3 * np.pi**2 + 81 * np.pi**4 / 630) / 2)
        for n in range(1, 11):
            a = 2.0 ** np.arange(n)
            h = np.r_[a, a[::-1]]
            cost = ((h[1:] + h[:-1]) ** 2 * (1 / h[1:] ** 3 + 1 / h[:-1] ** 3)).sum()
            self.assertAlmostEqual(cost, 40.5 - 32.5 / 2 ** (n - 1))
        for x in np.geomspace(0.1, 1e9, 100):
            self.assertLess(segment_bound(x, 40), 0.88 * INDEX * hbar / (40e-9) ** 3)

    def test_classical(self):
        self.assertAlmostEqual(detour(6, 4), 4)
        q = np.linspace(2, 10, 101)
        a, _ = pulse(q, np.exp(1j * q * 0.3), 245)
        self.assertAlmostEqual(a["shift_fs"], TIME_FS * 0.3, places=7)
        self.assertTrue(np.all(guide_tail(np.linspace(-4, 0.999, 50), 1, 3) == 0))
        v = quad(
            lambda u: np.exp(-2 * u) * guide_tail(u, 1, 3),
            1,
            30,
            epsabs=1e-13,
            epsrel=0,
        )[0]
        self.assertAlmostEqual(v + np.exp(-2), np.exp(-np.sqrt(13)), places=12)


ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/light-01"


def data(tag):
    with (ROOT / (tag + ".csv")).open() as f:
        return list(csv.DictReader(f))


class Evidence(unittest.TestCase):
    def test_phase_sign(self):
        rows = data("rays")
        self.assertEqual(len(rows), 201)
        for r in rows:
            self.assertGreater(float(r["signed_s"]), 0)
            if float(r["T"]):
                self.assertEqual(r["signed_physical_s"], "")
            self.assertAlmostEqual(
                (float(r["positive_s"]) - float(r["negative_s"]))
                / float(r["signed_s"]),
                1,
                places=7,
            )
        self.assertEqual(sum(float(r["signed_s"]) < 0 for r in data("screen")), 42)
        self.assertEqual(len(data("windows")), 1115)
        checks = data("pitch_check")
        a = checks[-3:]
        self.assertLess(
            np.ptp([float(r["advance_s"]) for r in a]) / float(a[-1]["advance_s"]), 2e-6
        )

    def test_time_support(self):
        self.assertEqual(len(data("transfer")) + len(data("higher")), 1104)
        for r in data("pulse"):
            self.assertGreater(float(r["shift_fs"]), 0)
        for r in data("front"):
            if float(r["t_fs"]) < float(r["delta_time_fs"]):
                self.assertEqual(float(r["tail_per_fs"]), 0)
        for r in data("beam"):
            self.assertGreater(float(r["padded_s"]), 0)

    def test_independent_open(self):
        rows = data("open")
        self.assertEqual(len(rows), 16)
        for r in rows:
            self.assertGreater(float(r["net_s"]), 0)
            self.assertGreater(float(r["body_s"]), 0)
            self.assertEqual(float(r["advance_s"]) > 0, r["metal"] == "PEC")

    def test_replay_harmonics(self):
        for r in data("pitch_check"):
            if int(r["m"]) != 11:
                continue
            t = np.linspace(-0.5, 0.5, 20001)
            f = np.cos(2 * np.pi * t[:, None] * np.arange(12)) @ np.array(
                [float(r[f"h{i}"]) for i in range(12)]
            )
            gain = phase_time(
                np.trapezoid(np.maximum(0, -f), t) * float(r["scale"]) * 40
            )
            self.assertAlmostEqual(gain / float(r["advance_s"]), 1, places=6)
