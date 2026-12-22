"""Independent checks on the portable evolve-01 archive, without CUDA or private data."""

import csv
import json
import sys
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.contacts import certificate, decode
from casimir_search.em.mesh import read_stl
from casimir_search.em.ranking import OBJECTIVES, compare_ranks

ROOT = Path(__file__).resolve().parents[1] / "results/electromagnetic/evolve-01"
sys.path.insert(0, str(ROOT.parents[2] / "scripts/campaigns/electromagnetic"))


def rows(name):
    with (ROOT / f"{name}.csv").open() as stream:
        return list(csv.DictReader(stream))


class ArchivedEvolution(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stats = json.loads((ROOT / "summary.json").read_text())
        cls.nets = json.loads((ROOT / "coefficients.json").read_text())
        cls.history = rows("history")
        cls.refined = rows("refinement")
        cls.verified = rows("verification")
        cls.levels = {"screen": {r["index"]: r for r in cls.history}}
        for r in [*cls.refined, *cls.verified]:
            cls.levels.setdefault(r["resolution"], {})[r["index"]] = r

    def test_original_screen_inputs_match_trial_keys(self):
        from pec_trial import SCREEN, key_for

        with np.load(ROOT / "screened.npz", allow_pickle=False) as archive:
            self.assertEqual(archive.files, ["nets"])
            nets = archive["nets"]
        self.assertEqual(nets.shape, (16106, 2, 5, 5))
        self.assertEqual(nets.dtype, np.float64)
        self.assertTrue(np.all(np.isfinite(nets)))
        for r, h in zip(self.history, nets, strict=True):
            self.assertEqual(key_for(h, SCREEN), r["key"], r["index"])
        for r in self.nets["refined"]:
            np.testing.assert_array_equal(nets[r["index"]], r["nets"])

    def test_device_accounting_and_population(self):
        stats = self.stats
        counts = {"seed": 10, "A": 4096, "B": 10000, "C": 2000}
        self.assertEqual(stats["trials"], counts)
        self.assertEqual([int(r["index"]) for r in self.history], list(range(16106)))
        self.assertEqual(len({r["key"] for r in self.history}), 16106)
        self.assertEqual(len(rows("holdout")), 64)
        self.assertEqual(len(self.refined), 3 * stats["refined"])
        self.assertEqual(len(self.verified), 8 * 10 + 5 * 2)
        expected = 64 + len(self.history) + 2 * stats["refined"] + len(self.verified)
        self.assertEqual(stats["solves"], expected)
        self.assertEqual(stats["distinct_solves"], expected)
        self.assertEqual(sum(r["evaluations"] for r in stats["devices"]), expected)
        self.assertAlmostEqual(
            stats["evaluation_gpu_hours"],
            sum(r["seconds"] for r in stats["devices"]) / 3600,
        )
        self.assertLessEqual(stats["wall_seconds"], 18000)
        for stage, n in counts.items():
            group = [r for r in self.history if r["stage"] == stage]
            self.assertEqual(len(group), n)
            if stage != "seed":
                for run in ("410041", "410088"):
                    self.assertEqual(sum(r["run"] == run for r in group), n // 2)
        for r in rows("holdout") + self.history + self.refined + self.verified:
            self.assertGreaterEqual(
                float(r["negative_magnitude"]),
                max(0, -0.027 * float(r["mean"])) - 1e-14,
            )
            self.assertLessEqual(
                float(r["min_mean_null"]), float(r["axial_mean_null"]) + 1e-13
            )

    def test_holdout_and_rankings(self):
        held = rows("holdout")
        for metric, sign in OBJECTIVES.items():
            a, b = [
                [sign * float(r[metric]) for r in held if r["resolution"] == level]
                for level in ("screen", "fine")
            ]
            result = compare_ranks(a, b)
            self.assertEqual(
                result["top_overlap"], self.stats["gate"][metric]["top_overlap"]
            )
            self.assertAlmostEqual(
                result["spearman"], self.stats["gate"][metric]["spearman"]
            )
            for tag in (
                "screen",
                "medium",
                "fine",
                "spatial",
                "target",
                "alternate",
                "flux32",
            ):
                leaderboard = [
                    r
                    for r in rows("leaderboards")
                    if r["objective"] == metric and r["resolution"] == tag
                ]
                reference = sorted(
                    self.levels[tag].values(), key=lambda r: sign * float(r[metric])
                )
                self.assertEqual(len(leaderboard), min(len(reference), 50))
                for i, r in enumerate(leaderboard):
                    self.assertEqual(int(r["rank"]), i + 1)
                    self.assertEqual(float(r["value"]), float(reference[i][metric]))
                    self.assertEqual(r["trial"], reference[i]["index"])
        leaders = sorted(
            (r for r in self.history if r["stage"] != "seed"),
            key=lambda r: float(r["mean"]),
        )[:50]
        for tag in ("medium", "fine"):
            self.assertTrue({r["index"] for r in leaders} <= self.levels[tag].keys())
        self.assertEqual(
            {r["trial"] for r in rows("shortlist")}, self.levels["fine"].keys()
        )
        self.assertEqual(
            {r["trial"] for r in rows("shortlist")[:5]}, self.levels["minus"].keys()
        )

    def test_exact_coefficients_and_exported_meshes(self):
        self.assertEqual(self.nets["knots"], [0] * 4 + [0.5] + [1] * 4)
        self.assertEqual(len(self.nets["refined"]), self.stats["refined"])
        for r in self.nets["refined"]:
            h = decode(r["chart"], r["genes"])
            np.testing.assert_allclose(h, r["nets"], rtol=0, atol=2e-14)
            sheets, proof = certificate(r["chart"], r["nets"])
            for key, x in proof.items():
                self.assertAlmostEqual(x, r[key], delta=1e-11)
            if r["index"] in self.nets["verified"]:
                mesh = read_stl(ROOT / "stl" / f"trial-{r['index']}.stl")
                xyz = np.concatenate([s.mesh(56, 1.6).triangles for s in sheets])
                np.testing.assert_allclose(mesh.triangles, xyz, atol=6e-8, rtol=0)

    def test_paired_changes_and_isolation(self):
        changes = [
            ("medium", "fine"),
            ("fine", "spatial"),
            ("spatial", "target"),
            ("target", "alternate"),
            ("target", "flux32"),
            ("flux24", "flux32"),
        ]
        pairs = rows("comparisons")
        self.assertEqual(len(pairs), 8 * 7)
        for r in pairs:
            i, j = r["trial"], r["reference"]
            gains = {}
            for tag in {key for edge in changes for key in edge}:
                gain = float(self.levels[tag][j]["mean"]) - float(
                    self.levels[tag][i]["mean"]
                )
                self.assertEqual(gain, float(r[tag]))
                gains[tag] = gain
            spread = sum(abs(gains[a] - gains[b]) for a, b in changes)
            self.assertAlmostEqual(float(r["spread"]), spread, delta=1e-18)
            resolved = abs(gains["target"]) > spread and (
                min(gains.values()) > 0 or max(gains.values()) < 0
            )
            self.assertEqual(resolved, r["verdict"] != "unresolved")
        for r in rows("contributions"):
            prefix = "pair44" if r["method"] == "RWG" else "flux32"
            mean = float(self.levels[prefix][r["trial"]]["mean"])
            self.assertAlmostEqual(
                sum(float(r[k]) for k in ("lower", "upper", "interaction")),
                mean,
                delta=2e-16,
            )

    def test_dashboard_uses_both_plates_and_matched_isolation_data(self):
        page = (ROOT / "report.html").read_text()
        template = (
            ROOT.parents[2] / "scripts/campaigns/electromagnetic/evolution.html"
        ).read_text()
        payload = page.split('id="data">')[1].split("</script>")[0]
        self.assertEqual(page, template.replace("{{DATA}}", payload))
        data = json.loads(payload)
        parts = {(r["trial"], r["method"]): r for r in data["parts"]}
        for r in data["cases"]:
            with self.subTest(trial=r["index"]):
                lower, upper = np.asarray(r["geometry"])
                self.assertEqual(upper.shape, (25, 25))
                np.testing.assert_array_equal(upper, np.zeros_like(upper))
                self.assertEqual(lower[12, 12] > 0, r["label"] != "flat")
                trial = str(r["index"])
                part = parts[r["index"], "RWG"]
                for name, tag in (
                    ("lower", "lower44"),
                    ("upper", "upper44"),
                    ("pair", "pair44"),
                ):
                    self.assertEqual(part[name], float(self.levels[tag][trial]["mean"]))
                self.assertLess(part["pair"], min(part["lower"], part["upper"]))

    def test_fields_and_frontier(self):
        page = (ROOT / "report.html").read_text()
        data = json.loads(page.split('id="data">')[1].split("</script>")[0])
        self.assertEqual(len(data["cloud"]), 16106)
        self.assertEqual(len(data["cases"]), 8)
        for r in data["cases"]:
            truth = self.levels["target"][str(r["index"])]
            for field, key in [("density", "mean"), ("nulls", "min_mean_null")]:
                self.assertEqual(len(r[field]), 8000)
                self.assertAlmostEqual(
                    np.mean(r[field]), float(truth[key]), delta=5.1e-12
                )
            self.assertAlmostEqual(np.linalg.norm(r["direction"]), 1)
        front = rows("pareto")
        self.assertEqual([int(r["index"]) for r in front], data["frontier"])
        a = np.array(
            [[float(r["mean"]), float(r["min_mean_null"])] for r in self.history]
        )
        ix = np.lexsort((a[:, 1], a[:, 0]))
        y = a[ix, 1]
        idx = ix[np.r_[True, np.diff(np.minimum.accumulate(y)) < 0]]
        self.assertEqual(set(map(tuple, a[idx])), set(map(tuple, a[data["frontier"]])))
