"""Phase 5 multi-body, geometry, optimization and numerical contracts."""

import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from casimir_search.elites import Elites
from casimir_search.em.integrate import integrate
from casimir_search.em.layouts import COUNTS, Layout, boundaries, certify
from casimir_search.em.mesh import square
from casimir_search.em.pair import integrate_many
from casimir_search.em.panels import PanelRule

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "scripts/campaigns/electromagnetic")
)


class LayoutTests(unittest.TestCase):
    def test_area_constraints_and_counts(self):
        from topology_designs import SIZES, decode

        for family, counts in COUNTS.items():
            for n in counts:
                for x in (0.0, 1.0):
                    design = decode(family, n, [x] * SIZES[family])
                    bodies = boundaries(design, 26, mode="adaptive")
                    info = certify(design, bodies)
                    self.assertAlmostEqual(info["mesh_area"], 18, delta=0.035)
        with self.assertRaises(ValueError):
            boundaries(Layout("stack", 3, (0.01, 0, 0)), 12)
        with self.assertRaises(ValueError):
            certify(Layout("dish", 2, ()), [square(3, -0.4, 4), square(3, 0.6, 4)])

    def test_profile_and_split(self):
        from topology_designs import controls

        controls = controls()
        self.assertEqual(len(controls), 25)
        for key, design in controls.items():
            mesh = boundaries(design, 32)
            info = certify(design, mesh)
            self.assertAlmostEqual(info["mesh_area"], 18, delta=0.0002)
            if key.startswith(("width", "depth")):
                d, w, q = design.params[:3]
                self.assertAlmostEqual(2 * d * q / w**2, 0.145)
        pair = boundaries(controls["split-50"], 32)
        np.testing.assert_allclose(pair[0].triangles * [1, 1, -1], pair[1].triangles)
        adaptive = boundaries(controls["reference"], 32, mode="adaptive")
        self.assertFalse(
            np.allclose(
                adaptive[0].triangles,
                boundaries(controls["reference"], 32)[0].triangles,
            )
        )

    def test_intergroup_correction_and_permutation(self):
        design = Layout("walls", 4, (0.045, 0.95, 2.0, 0.25, 0.0, 1.8, 0.51, 0.89))
        bodies = boundaries(design, 6)
        kw = {"order": 6, "panels": PanelRule(4, near=1.5), "probe_degree": 5}
        probes = np.array([[0.09, 0.1, -0.04], [0.0, 0.0, 0.0]])
        ref = integrate(bodies, probes, **kw)
        for group in (bodies, bodies[::-1]):
            test = integrate_many(group, probes, **kw)
            self.assertEqual(test.edges, ref.edges)
            np.testing.assert_allclose(test.tensor, ref.tensor, atol=2e-12, rtol=0)
        self.assertGreater(
            np.max(abs(ref.tensor - integrate_many(bodies[:2], probes, **kw).tensor)),
            1e-6,
        )

    def test_archive_survives_displacement(self):
        a = Elites()
        for key, loss in enumerate([0.0, 0.09, 0.40]):
            a.add("x", key, loss)
        a.refine("x", 0, 0.06)
        a.refine("x", 1, 0.05)
        self.assertEqual(a.elite("x"), 1)
        self.assertEqual(a.contenders("x"), [0, 1])
        with self.assertRaises(ValueError):
            a.add("y", 3, float("nan"))

    def test_variable_count_deterministic_campaign(self):
        from contextlib import redirect_stdout
        from io import StringIO

        from topology import experiment

        class Toy:
            cache = ()

            def measure(self, requests):
                return [
                    {"mean": -d.count, "min_mean_null": d.count} for d, _, _ in requests
                ]

        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            lab = Toy()
            lab.root = Path(tmp)
            experiment(lab)
            path = lab.root / "study.json"
            first = path.read_text()
            experiment(lab)
            self.assertEqual(first, path.read_text())
            rows = {r["id"]: r for r in json.loads(first)["records"]}
            self.assertEqual(len(rows), 537)
            for letter in ("A", "B"):
                changes = [
                    r["count"] - rows[r["parent"]]["count"]
                    for k, r in rows.items()
                    if k.startswith(letter) and r.get("parent")
                ]
                self.assertEqual(set(changes), {-1, 0, 1})

    def test_wall_spacing_and_symmetric_depth_sweep(self):
        from channel import sweep
        from topology import layout_of

        cases = sweep()
        self.assertEqual(len(cases), 51)
        for key, row in cases.items():
            shape = layout_of(row)
            dense = certify(shape, boundaries(shape, 46, "adaptive"))
            self.assertAlmostEqual(dense["mesh_area"], 18, delta=0.012)
            if key == "strict":
                self.assertAlmostEqual(dense["gap_bound"], 1)
            elif key.startswith("walls"):
                self.assertAlmostEqual(dense["gap_bound"], shape.params[0])
