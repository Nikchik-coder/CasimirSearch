import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "scripts/campaigns/electromagnetic")
)
from unittest.mock import patch

from evolution_analysis import (
    PAIRED,
    comparison,
    contributions,
    history_curves,
    pareto,
    short_list,
)
from evolution_archive import portable_trial, replay, save_inputs, write_stl
from pack_evolution import table
from pec_trial import SCREEN, key_for
from population import controls

from casimir_search.em.contacts import certificate
from casimir_search.em.mesh import read_stl


class EvidenceTests(unittest.TestCase):
    def test_portable_and_private_replay_fail_closed(self):
        population = list(controls())
        records = [
            {
                "index": i,
                "stage": "seed",
                "generation": 0,
                "run": p.run,
                "chart": p.chart,
                "label": p.label,
                "mean": -0.1 * i,
                "key": key_for(p.nets(), SCREEN),
            }
            for i, p in enumerate(population)
        ]

        def fake_schedule(submit):
            losses = submit("seed", 0, population)
            self.assertEqual(losses, [r["mean"] for r in records])

        with (
            patch("evolution_archive.run_campaign", fake_schedule),
            TemporaryDirectory() as d,
        ):
            table(Path(d), "history", records)
            row = portable_trial(Path(d) / "history.csv", 3)
            self.assertEqual(row["genes"], population[3].genes.tolist())
            for r, p in zip(records, population, strict=True):
                r["genes"] = p.genes.tolist()
            replay(records)
            save_inputs(Path(d) / "screened.npz", records)
            with patch("evolution_archive.run_campaign", side_effect=AssertionError):
                r = portable_trial(Path(d) / "history.csv", 3)
                np.testing.assert_array_equal(r["nets"], population[3].nets())
            records[2]["key"] = "stale"
            with self.assertRaisesRegex(ValueError, "candidate 2"):
                replay(records)

    def test_paired_cancellation_and_reversal(self):
        a, b = [
            {"index": i, **{tag: {"mean": -i - 10 * j} for j, tag in enumerate(PAIRED)}}
            for i in (2, 1)
        ]
        self.assertEqual(comparison(a, b)["verdict"], "ahead")
        self.assertEqual(comparison(a, b)["spread"], 0.0)
        self.assertEqual(comparison(b, a)["verdict"], "behind")
        a["flux24"]["mean"] += 1.01
        self.assertEqual(comparison(a, b)["verdict"], "unresolved")
        a["flux24"]["mean"] -= 0.4
        self.assertEqual(comparison(a, b)["verdict"], "ahead")
        a["alternate"]["mean"] += 0.7
        self.assertEqual(comparison(a, b)["verdict"], "unresolved")
        for r in (a, b):
            r.update(run=10, chart="pocket")
        b["medium"]["mean"] -= 2
        records = list(short_list([a, b], [a]))
        self.assertTrue(records[-1]["within_mesh_change"])
        self.assertFalse(records[-1]["stage_e"])

    def test_pareto_ties_and_dominance(self):
        scores = [(-3, 0), (-2, -2), (-2, -1), (-1, -3), (-1, -3), (0, -3)]
        rows = [
            {"index": i, "mean": x, "min_mean_null": y}
            for i, (x, y) in enumerate(scores)
        ]
        self.assertEqual([r["index"] for r in pareto(rows[::-1])], [0, 1, 4, 3])

    def test_independent_history(self):
        rows = [
            {"run": r, "stage": "A", "generation": i, "mean": x}
            for r, i, x in [(0, 0, -10), (4, 0, -1), (4, 0, -3), (4, 1, -2), (7, 0, -2)]
        ]
        curves = history_curves(rows)
        self.assertEqual(curves[4], [["A", 0, 2, -3], ["A", 1, 3, -3]])
        self.assertEqual(curves[7], [["A", 0, 1, -2]])
        self.assertNotIn(0, curves)

    def test_signed_contribution(self):
        r = {"index": 1}
        for tag, x in zip(
            ("pair44", "lower44", "upper44", "flux32", "lower32", "upper32"),
            (-10, -8, -3, -9, -8, -0.25),
            strict=True,
        ):
            r[tag] = {"mean": x}
        self.assertEqual([d["interaction"] for d in contributions([r])], [1, -0.75])

    def test_binary_mesh_preserves_sheets(self):
        p = list(controls())[3]
        sheets, _ = certificate(p.chart, p.nets())
        with TemporaryDirectory() as d:
            path = Path(d) / "test.stl"
            write_stl(path, sheets)
            t = read_stl(path).triangles
            self.assertEqual(t.shape, (12544, 3, 3))
            self.assertAlmostEqual(t[:, :, 2].min(), -0.53)
            self.assertAlmostEqual(t[:, :, 2].max(), 0.5)
            self.assertEqual(
                len(np.unique(t[:, :, 2])), len(np.unique(t[:6272, :, 2])) + 1
            )
