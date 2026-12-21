"""Cross-check tabulated measurements against the portable outputs."""

import csv
import itertools
import json
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.maps import fields

RESULTS = Path(__file__).resolve().parents[1] / "results"


class EvidenceTests(unittest.TestCase):
    def test_device_agreement_without_cuda(self):
        def checks(run):
            with (RESULTS / "shapes_3d" / run / "checks.csv").open() as stream:
                return list(csv.DictReader(stream))

        cpu = checks("cpu-match-01")
        gpu = checks("gpu-pilot-01")
        self.assertEqual(len(cpu), 24)
        self.assertEqual(len(cpu), len(gpu))
        for a, b in zip(cpu, gpu):
            self.assertEqual(a.keys(), b.keys())
            for key in a:
                if key in ("design", "family"):
                    self.assertEqual(a[key], b[key])
                else:
                    self.assertAlmostEqual(float(a[key]), float(b[key]), delta=1e-12)

    def test_map_archive(self):
        root = RESULTS / "electromagnetic"
        html = (root / "compare.html").read_text()
        viewer = json.loads(
            html.split('<script type="application/json" id="maps">')[1].split(
                "</script>"
            )[0]
        )
        folders = [p.parent for p in root.glob("pec-*/*-map-*/map.csv")]
        self.assertEqual(set(viewer), {p.name for p in folders})
        for folder in folders:
            with self.subTest(run=folder.name):
                rows = np.loadtxt(folder / "map.csv", skiprows=1, delimiter=",")
                t = rows[:, 8:].reshape(-1, 4, 4)
                self.assertTrue(np.all(np.isfinite(rows)))
                np.testing.assert_allclose(t, t.transpose(0, 2, 1), atol=1e-14)
                np.testing.assert_allclose(
                    t[:, 0, 0], np.trace(t[:, 1:, 1:], axis1=1, axis2=2), atol=1e-14
                )
                values = fields(t, (0, 0, 1))
                np.testing.assert_allclose(
                    rows[:, 3:8], np.column_stack(list(values.values())), atol=1e-13
                )
                item = viewer[folder.name]
                np.testing.assert_allclose(
                    item["values"], rows[:, 3:6].T, rtol=0, atol=5.1e-12
                )
                z, y, x = np.meshgrid(*[item["axis"]] * 3, indexing="ij")
                np.testing.assert_allclose(
                    rows[:, :3],
                    np.stack((x, y, z), axis=-1).reshape(-1, 3),
                    rtol=0,
                    atol=5.1e-11,
                )
                summary = json.loads((folder / "summary.json").read_text())
                volume = (0.6 if folder.name.startswith("shell") else 0.3) ** 3
                for field, column in [
                    ("energy_in_cube", 3),
                    ("negative_volume", 6),
                    ("nec_volume", 7),
                ]:
                    self.assertAlmostEqual(
                        summary[field], volume * rows[:, column].mean(), delta=1e-13
                    )
                forces = np.loadtxt(
                    folder / "forces.csv", skiprows=1, delimiter=",", ndmin=2
                )
                np.testing.assert_allclose(forces[:, 1:].sum(0), 0, atol=1e-12)


class PhaseTwoTests(unittest.TestCase):
    root = RESULTS / "electromagnetic" / "convergence-01"

    def read_rows(self, name):
        with (self.root / (name + ".csv")).open() as stream:
            return list(csv.DictReader(stream))

    def test_primary_threshold_and_independent_axes(self):
        from collections import defaultdict

        from casimir_search.em.metrics import variation
        from casimir_search.em.refinement import sequences

        groups = defaultdict(list)
        for row in self.read_rows("convergence"):
            groups[row["shape"], row["axis"]].append(row)
        status = json.loads((self.root / "status.json").read_text())
        self.assertEqual(status["threshold"], 0.02)
        for shape in ("shell", "flat", "bowls"):
            for name, cases in sequences(shape).items():
                group = groups[shape, name]
                self.assertEqual(len(group), len(cases))
                for row, c in zip(group, cases):
                    for key in ("faces", "order", "grid", "cutoff", "width", "grading"):
                        self.assertEqual(float(row[key]), getattr(c, key))
        decisions = []
        for (shape, name), group in groups.items():
            for a, b in itertools.pairwise(group):
                for field in ("mean", "negative_energy", "negative_volume"):
                    delta = variation(float(a[field]), float(b[field]))
                    if np.isfinite(delta):
                        self.assertAlmostEqual(delta, float(b[field + "_step"]))
                    else:
                        self.assertEqual(b[field + "_step"], "unbounded")
                self.assertEqual(int(b["mean_pass"]), int(float(b["mean_step"]) < 0.02))
            passed = bool(int(group[-1]["mean_pass"]))
            decisions.append(passed)
            self.assertEqual(status["last_step_pass"][shape][name], passed)
        self.assertEqual(status["all_last_steps_pass"], all(decisions))

    def test_report_and_spatial_profile(self):
        html = (self.root / "report.html").read_text()
        viewer = json.loads(
            html.split('<script type="application/json" id="series">')[1].split(
                "</script>"
            )[0]
        )
        source = self.read_rows("convergence")
        self.assertEqual(len(viewer), len(source))
        for display, row in zip(viewer, source):
            for k, v in display.items():
                if isinstance(v, str):
                    self.assertEqual(row[k], v)
                elif v is None:
                    self.assertEqual(row[k], "")
                else:
                    self.assertEqual(float(row[k]), v)
        for row in source:
            if row["axis"] != "grid_faces4000":
                continue
            group = [
                r
                for r in self.read_rows("profiles")
                if r["faces"] == row["faces"] and r["grid"] == row["grid"]
            ]
            self.assertEqual(len(group), int(row["grid"]))
            self.assertAlmostEqual(
                np.mean([float(r["mean"]) for r in group]), float(row["mean"])
            )
            self.assertAlmostEqual(
                np.mean([float(r["negative_fraction"]) for r in group]),
                float(row["negative_volume"]) / float(row["extent"]) ** 3,
            )

    def test_fixed_facet_controls(self):
        rows = self.read_rows("subdivision")
        self.assertEqual(len(rows), 9)
        for i in range(0, len(rows), 3):
            base, split, resampled = rows[i : i + 3]
            self.assertEqual(split["model"], "split")
            self.assertEqual(float(split["max_vertex_motion"]), 0.0)
            self.assertEqual(4 * int(base["faces"]), int(split["faces"]))
            self.assertEqual(split["faces"], resampled["faces"])
            self.assertGreater(float(resampled["max_vertex_motion"]), 0.0)
            for r in (base, split, resampled):
                u = float(r["mean"])
                self.assertAlmostEqual(
                    u, float(r["electric_mean"]) + float(r["magnetic_mean"]), places=12
                )
                self.assertAlmostEqual(
                    u, float(r["isolated_sum"]) + float(r["interaction"]), places=12
                )


class PanelEvidenceTests(unittest.TestCase):
    root = RESULTS / "electromagnetic" / "quadrature-01"

    def read_rows(self, name):
        with (self.root / (name + ".csv")).open() as stream:
            return list(csv.DictReader(stream))

    def test_device_and_pair_agreement(self):
        rows = self.read_rows("runs")
        self.assertEqual(len(rows), 235)
        for key, count in (("max_abs_cpu_error", 24), ("max_abs_direct_error", 4)):
            errors = [float(r[key]) for r in rows if r[key]]
            self.assertEqual(len(errors), count)
            self.assertLess(max(errors), 2e-11)
        for r in rows:
            self.assertAlmostEqual(
                float(r["mean"]),
                float(r["electric_mean"]) + float(r["magnetic_mean"]),
                places=12,
            )
        for r in self.read_rows("steps"):
            self.assertEqual(
                int(r["mean_step_below_2pct"]), int(float(r["mean_step"]) < 0.02)
            )

    def test_report_and_fine_mesh_steps(self):
        html = (self.root / "report.html").read_text()
        data = json.loads(
            html.split('<script type="application/json" id="data">')[1].split(
                "</script>"
            )[0]
        )
        source = self.read_rows("runs")
        for shape, grading in itertools.product(("flat", "bowls"), (0.0, 1.6)):
            values = [
                (n, u) for s, n, g, u in data["mesh"] if s == shape and g == grading
            ]
            self.assertEqual(
                [n for n, _ in values], [1024, 2304, 4096, 6400, 9216, 12544]
            )
            for n, u in values:
                group = [
                    r
                    for r in source
                    if r["shape"] == shape
                    and float(r["grading"]) == grading
                    and int(r["faces"]) == n
                    and r["method"] == "full"
                    and r["part"] == "all"
                    and r["grid"] == "10"
                    and r["order"] == "32"
                    and not r["max_abs_direct_error"]
                ]
                self.assertEqual(len(group), 1)
                self.assertEqual(float(group[0]["mean"]), u)
            for (_, a), (_, b) in itertools.pairwise(values[-3:]):
                self.assertLess(abs(b / a - 1), 0.02)
        layers = sorted(
            [
                [
                    float(r[k])
                    for k in (
                        "faces",
                        "grading",
                        "z",
                        "min",
                        "mean",
                        "max",
                        "negative_fraction",
                    )
                ]
                for r in self.read_rows("outer_layers")
                if r["grid"] == "20" and float(r["z"]) >= 0.14249
            ]
        )
        self.assertEqual(len(layers), 85)
        self.assertEqual(data["edge"], layers)

    def test_matched_controls(self):
        controls = self.read_rows("matched")
        signs = self.read_rows("matched_signs")
        self.assertEqual(len(controls), 14)
        for row, profile in zip(controls, signs, strict=True):
            for key in ("shape", "faces", "grading", "grid"):
                self.assertEqual(row[key], profile[key])
            for key, expected in (
                ("smooth_area", 9.0),
                ("gap", 1.0),
                ("clearance", 0.35),
            ):
                self.assertAlmostEqual(float(row[key]), expected, places=11)
            self.assertAlmostEqual(
                float(row["negative_volume"]) / 0.027, float(profile["midpoint"])
            )
            for method in ("linear", "pchip"):
                self.assertLessEqual(
                    float(profile["both"]) - 1e-14, float(profile[method])
                )
                self.assertLessEqual(
                    float(profile[method]), float(profile["either"]) + 1e-14
                )
