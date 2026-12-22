"""Audit portable geometry keys, target scores and active selection with no GPU."""

import csv
import json
import sys
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

from casimir_search.em.observables import minimum_null_stress

BASE = Path(__file__).resolve().parents[1]
ROOT = BASE / "results/electromagnetic/topology-01"
sys.path.insert(0, str(BASE / "scripts/campaigns/electromagnetic"))


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def check_bundle(test, folder):
    from topology import layout_of
    from topology_field import signature

    layouts = {
        r["id"]: layout_of(r) for r in json.loads((folder / "layouts.json").read_text())
    }
    stats = json.loads((folder / "summary.json").read_text())
    rows = read(folder / "scores.csv")
    test.assertEqual(Counter(r["level"] for r in rows), stats["requests"])
    test.assertEqual(len({r["key"] for r in rows}), stats["evaluations"])
    test.assertEqual(sum(r["solves"] for r in stats["devices"]), stats["evaluations"])
    test.assertEqual(stats["attempts"][-1]["exit"], 0)
    for r in rows:
        geometry = layouts[r["id"]]
        label, _, part = r["level"].partition("_")
        test.assertEqual(
            signature(geometry, label, int(part) if part else None), r["key"]
        )
        test.assertEqual(geometry.count, int(r["count"]))
        test.assertGreaterEqual(float(r["gap_bound"]), 0.1 - 1e-12)
        test.assertGreaterEqual(float(r["clearance_bound"]), 0.35 - 1e-12)
        test.assertLess(abs(float(r["mesh_area"]) - 18), 0.05)
        t = np.zeros((4, 4))
        t[0, 0] = float(r["mean"])
        for i in range(1, 4):
            for j in range(i, 4):
                t[i, j] = t[j, i] = float(r[f"T{i}{j}"])
        test.assertAlmostEqual(
            float(minimum_null_stress(t)), float(r["min_mean_null"]), places=12
        )
        test.assertAlmostEqual(t[0, 0], np.trace(t[1:, 1:]), places=12)
    if (folder / "contributions.csv").exists():
        lookup = {(r["id"], r["level"]): r for r in rows}
        for c in read(folder / "contributions.csv"):
            key = c["id"]
            metric = c["observable"]
            total = sum(
                float(lookup[key, f"fine_{i}"][metric])
                for i in range(layouts[key].count)
            )
            test.assertAlmostEqual(total, float(c["isolated_sum"]), places=14)
            test.assertAlmostEqual(
                total + float(c["interaction"]),
                float(lookup[key, "fine"][metric]),
                places=14,
            )
    return rows


class StoredTopology(unittest.TestCase):
    def test_primary(self):
        rows = check_bundle(self, ROOT)
        self.assertEqual(len(rows), 649)
        self.assertEqual(len({r["key"] for r in rows}), 641)
        self.assertEqual(
            {r["id"] for r in rows if r["level"] == "target"},
            {"flat", "p4", "B100", "B196", "A106"},
        )
        proposals = [r for r in rows if r["level"] == "screen"]
        archive = json.loads((ROOT / "archives.json").read_text())
        for letter, summary in zip(("A", "B"), archive, strict=True):
            ids = {r["id"] for r in proposals if r["id"].startswith(letter)}
            self.assertEqual(len(ids), 256)
            for cell in summary["cells"]:
                self.assertIn(cell["elite"], cell["retained"])
                self.assertLessEqual(set(cell["retained"]), ids)

    def test_one_factor_settings(self):
        from dataclasses import replace

        from topology_field import ALL_RULES

        mesh = ALL_RULES["mesh50"]
        self.assertEqual(replace(mesh, cells=46), ALL_RULES["fine"])
        self.assertEqual(replace(mesh, cells=54), ALL_RULES["mesh54"])
        freq = ALL_RULES["freq48"]
        self.assertEqual(replace(mesh, order=48, cutoff=48.0), freq)
        self.assertEqual(replace(freq, grid=20), ALL_RULES["target"])

    def test_followup_and_one_factor_series(self):
        channel = check_bundle(self, ROOT / "channel")
        extra = check_bundle(self, ROOT / "resolution")
        self.assertEqual(len([r for r in channel if r["level"] == "screen"]), 51)
        self.assertEqual(len(extra), 20)
        lookup = {
            (r["id"], r["level"]): r
            for r in [*read(ROOT / "scores.csv"), *channel, *extra]
        }
        for key in ("B100", "B196", "walls-6-0.1", "paired-0.55-0.27"):
            faces = [
                int(lookup[key, label]["faces"])
                for label in ("fine", "mesh50", "mesh54")
            ]
            self.assertLess(faces[0], faces[1])
            self.assertLess(faces[1], faces[2])
            for label in ("freq48", "target"):
                self.assertEqual(int(lookup[key, label]["faces"]), faces[1])
        for level in (
            "screen",
            "adaptive",
            "fine",
            "alternate",
            "flux",
            "target",
            "mesh50",
            "mesh54",
            "edge50",
            "flux32",
            "freq48",
        ):
            self.assertLess(
                float(lookup["walls-6-0.1", level]["mean"]),
                float(lookup["paired-0.55-0.27", level]["mean"]),
            )
        for level in ("screen", "adaptive", "fine", "alternate", "flux", "target"):
            self.assertGreaterEqual(
                float(lookup["strict", level]["gap_bound"]), 1 - 1e-12
            )

    def test_report_contains_the_same_targets(self):
        from view_topology import data, render

        view = data(ROOT)
        self.assertEqual(len(view["finalists"]), 11)
        self.assertEqual(len(view["gaps"]), 18)
        winners = {
            min(view["finalists"], key=lambda d, i=i: d["scores"]["target"][i])["id"]
            for i in (0, 1)
        }
        self.assertEqual(winners, {"walls-6-0.1"})
        self.assertEqual(render(ROOT), (ROOT / "report.html").read_text())
