"""Cross-check tabulated measurements against the portable outputs."""

import csv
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
