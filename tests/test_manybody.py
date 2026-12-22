import sys
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.enclosure import Case, area, audit, channel
from casimir_search.em.layouts import Layout, boundaries
from casimir_search.em.manybody import irreducible, orders

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "scripts/campaigns/electromagnetic")
)


class MechanismTests(unittest.TestCase):
    def test_inversion(self):
        rng = np.random.default_rng(42)
        latent = rng.normal(size=(64, 4, 4))
        latent[0] = 0
        data = {
            i: sum(latent[j] for j in range(64) if j & i == j) for i in range(1, 64)
        }
        inferred = irreducible(data, 6)
        np.testing.assert_allclose(inferred, latent, atol=1e-13)
        np.testing.assert_allclose(orders(inferred).sum(0), data[63])
        del data[1]
        with self.assertRaises(ValueError):
            irreducible(data, 6)

    def test_fixed_subsets(self):
        from enclosure_field import mesh, rule
        from mechanism import GAPS, reference

        baseline = boundaries(Layout("channel", 6, (0.1, 2.6, 0.5)), 46)
        case = reference()
        for mask in (1, 12, 16, 19, 63):
            bodies, info = mesh(case, rule(46), mask)
            for a, b in zip(
                bodies,
                [b for i, b in enumerate(baseline) if mask & (1 << i)],
                strict=True,
            ):
                np.testing.assert_allclose(a.triangles, b.triangles, atol=1e-14)
        for gap in GAPS:
            info = audit(reference(gap), list(channel(reference(gap), 46, True)))
            self.assertAlmostEqual(info["gap"], gap)
        with self.assertRaises(ValueError):
            audit(Case("channel", 6), list(channel(reference(0.01), 38, True)))

    def test_scaling(self):
        from enclosure_field import mesh, rule
        from scaling import designs

        from casimir_search.em.basis import _edge_pairs
        from casimir_search.em.counts import REGULAR

        cases = dict(designs())
        self.assertEqual(len(cases), 78)
        for case in cases.values():
            with self.subTest(case=case):
                for cells in (30, 42):
                    bodies, info = mesh(case, rule(cells), (1 << case.count) - 1)
                    self.assertAlmostEqual(info["area"], 18.0)
                    if case.family in REGULAR.values():
                        self.assertGreater(
                            len(_edge_pairs(bodies[0].triangles)),
                            len(bodies[0].triangles),
                        )

    def test_evolution(self):
        from enclosure_field import mesh, rule
        from optimize_box import GENERATIONS, SIDES, Population

        for index, side in enumerate(SIDES):
            p = Population("A", index)
            scores = {}
            for gen in range(GENERATIONS):
                batch = p.batch(gen)
                for k, case in batch.items():
                    scores[k] = {"mean": float(np.mean(case.params))}
                    _, info = mesh(case, rule(24, 5, 16), 63)
                    self.assertAlmostEqual(info["area"], 18.0)
                    self.assertGreaterEqual(info["clearance"], 0.35 - 1e-10)
                p.rank(scores)
            self.assertEqual(len(p.ranked), 98)
            ref = Case("walls", 6, tuple(p.genes[f"A{index}-0-00"]), side)
            bodies, info = mesh(ref, rule(46), 63)
            self.assertAlmostEqual(info["gap"], 0.1)
            if not index:
                self.assertAlmostEqual(area(bodies[0]), 6.28)

    def test_stepped_tilt(self):
        from dataclasses import asdict

        from yee_finalists import nominees, series

        from casimir_search.em.walls import seed

        data = {"stage": "complete", "records": [], "designs": {}}
        for key in ("A0-0-00", "A1", "A2", "A3", "B0"):
            x = seed(1.05)
            if key == "B0":
                x[17] = 0.26
                x[45] = 1
            case = Case("walls", 6, tuple(x), (0.30, 0.45, 0.6, 0.9)[int(key[1])])
            data["records"].append(
                {
                    "name": key,
                    "mean": 0.0,
                    "min_mean_null": 0.0,
                    "level": "target",
                    "cells": 48,
                }
            )
            data["designs"][key] = asdict(case)
        boxes = nominees(data)
        self.assertEqual(len(boxes["B0-steps6"][1]), 16)
        self.assertEqual(len(list(series(boxes))), 4)

    def test_volume_replay_tracks_cache_hits(self):
        from tempfile import TemporaryDirectory

        from pack_enclosures import Replay
        from yee_study import solve

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "cache.jsonl").touch()
            lab = Replay(root, root)
            lab.cache["hit"] = {"mean": 1.0}
            self.assertEqual(lab.batch(["hit"], {}, solve), [{"mean": 1.0}])
            self.assertEqual(lab.seen, {"hit"})
            with self.assertRaises(ValueError):
                lab.batch(["miss"], {"miss": None}, solve)
