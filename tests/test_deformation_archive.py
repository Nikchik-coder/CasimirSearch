"""Recompute the portable Phase 3 comparisons without a device or private files."""

import csv
import json
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.deformations import designs
from casimir_search.em.ranking import OBJECTIVES, compare_ranks

ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/deform-01"


def rows(name):
    with (ROOT / f"{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


class DeformationEvidence(unittest.TestCase):
    def test_device_and_mirror_overlap(self):
        records = rows("runs")
        self.assertEqual(len(records), 353)
        for key, count in (
            ("direct", 5),
            ("mirror", 2),
            ("swap", 5),
            ("reflect", 5),
            ("max_cpu_delta", 121),
            ("phase2_delta", 6),
        ):
            values = [float(r[key]) for r in records if r[key]]
            self.assertEqual(len(values), count)
            self.assertLess(max(values), 2e-11)
        for r in records:
            self.assertEqual(
                int(r["edges"]), 2 * (3 * int(r["cells"]) ** 2 - 2 * int(r["cells"]))
            )
            self.assertLess(float(r["max_trace"]), 1e-12)

    def test_raw_objectives_and_leaderboards(self):
        html = (ROOT / "report.html").read_text()
        data = json.loads(html.split('id="data">')[1].split("</script>")[0])
        self.assertEqual(set(data["original"]), set(designs()))
        self.assertEqual(len(data["series"]), 45)
        for r in [*rows("runs"), *rows("sensitivity"), *rows("depth_check")]:
            if (
                r.get("worker") == "cpu"
                or r.get("stage") == "check"
                or ("label" in r and not r["label"].startswith("depth"))
            ):
                continue
            values = [float(r[k]) for k in OBJECTIVES]
            np.testing.assert_array_equal(values, data["series"][r["name"]][r["cells"]])
            self.assertGreaterEqual(values[1], max(0.0, -0.027 * values[0]) - 1e-14)
            self.assertLessEqual(values[2], float(r["axial_mean_null"]) + 1e-14)
        for j, (objective, sign) in enumerate(OBJECTIVES.items()):
            for name, count in (("leaders", 37), ("extended", 45)):
                board = [r for r in rows(name) if r["objective"] == objective]
                self.assertEqual(
                    [int(r["rank"]) for r in board], list(range(1, count + 1))
                )
                flat = data["series"]["flat"]["56"][j]
                prev = -np.inf
                for r in board:
                    val = data["series"][r["name"]]["56"][j]
                    self.assertGreaterEqual(sign * val, prev)
                    self.assertAlmostEqual(sign * (flat - val), float(r["gain56"]))
                    self.assertAlmostEqual(val, float(r["value56"]))
                    prev = sign * val
            for filename, names in (
                ("rankings", data["original"]),
                ("holdout", list(data["series"])),
            ):
                for r in rows(filename):
                    if r["objective"] != objective:
                        continue
                    a, b = [
                        np.array([sign * data["series"][s][n][j] for s in names])
                        for n in (r["cells"], "56")
                    ]
                    self.assertEqual(names[np.argmin(a)], r["screen_winner"])
                    self.assertEqual(names[np.argmin(b)], r["fine_winner"])
                    test = compare_ranks(a, b)
                    self.assertAlmostEqual(float(r["spearman"]), test["spearman"])
                    self.assertEqual(int(r["top_overlap"]), test["top_overlap"])
                    top5 = np.argsort(b)[:5]
                    flat = names.index("flat")
                    aligned = np.array_equal(np.sign(a - a[flat]), np.sign(b - b[flat]))
                    passed = (
                        test["rank_pass"]
                        and aligned
                        and max(abs(a[top5] / b[top5] - 1)) < 0.02
                    )
                    self.assertEqual(str(passed), r["pass"])

    def test_same_flat_inputs_for_sensitivity_checks(self):
        tests = rows("sensitivity")
        self.assertEqual(len(tests), 42)
        self.assertEqual(len({(r["label"], r["name"]) for r in tests}), 42)
        for name in ("flat", "dent-03"):
            expected = next(
                float(r["mean"])
                for r in rows("runs")
                if r["worker"] != "cpu" and r["cells"] == "32" and r["name"] == name
            )
            grid10 = next(
                float(r["mean"])
                for r in tests
                if r["label"] == "order16" and r["name"] == name
            )
            self.assertLess(abs(grid10 / expected - 1), 0.01)
            self.assertEqual(len([r for r in tests if r["name"] == name]), 13)
        flat = next(
            r for r in tests if r["name"] == "flat" and r["label"] == "reference"
        )
        prior = next(
            r for r in rows("runs") if r["name"] == "flat" and r["cells"] == "40"
        )
        for key in OBJECTIVES:
            self.assertAlmostEqual(float(flat[key]), float(prior[key]), delta=1e-12)

    def test_preflight_considers_both_panels(self):
        for r in rows("costs"):
            self.assertEqual(
                r["screen_pass"] == "True",
                r["primary_pass"] == r["extended_pass"] == "True",
            )
            self.assertAlmostEqual(
                float(r["projected_hours"]),
                sum(float(r[k]) for k in ("sobol_s", "de_s", "cma_s", "verify_50_s"))
                / 3600,
            )
            self.assertEqual(r["independent_5_s"], "")
