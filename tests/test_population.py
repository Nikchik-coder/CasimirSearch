import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "scripts/campaigns/electromagnetic")
)
from evolve import audit
from pec_trial import FINE, SCREEN, Devices, Rule, key_for, triangles
from population import CHARTS, SEEDS, controls, run_campaign, scramble

from casimir_search.em.contacts import certificate
from casimir_search.em.matched import faceted_area


class PopulationTests(unittest.TestCase):
    def test_seed_families(self):
        cases = list(controls())
        self.assertEqual(len(cases), 10)
        peak = cases[3].nets()
        self.assertAlmostEqual(peak[0, 2, 2], 0.12)
        for p in cases + list(scramble(SEEDS[0], 6)):
            certificate(p.chart, p.nets())

    def test_batched_search(self):
        def replay():
            counts = {}
            log = []

            def submit(phase, generation, pts):
                counts[phase] = counts.get(phase, 0) + len(pts)
                if phase == "B":
                    self.assertEqual(
                        {(p.run, p.chart) for p in pts},
                        {(r, c) for r in SEEDS for c in CHARTS},
                    )
                log.extend(p.genes.tobytes() for p in pts)
                return [float((p.genes**2).sum()) for p in pts]

            run_campaign(submit, power=8, generations=2, rounds=2)
            self.assertEqual(counts, {"seed": 10, "A": 512, "B": 400, "C": 80})
            return log

        self.assertEqual(replay(), replay())

    def test_cache(self):
        p = list(controls())[4]
        key = key_for(p.nets(), SCREEN)
        self.assertNotEqual(key, key_for(p.nets(), FINE))
        with TemporaryDirectory() as d:
            root = Path(d)
            (root / "cache.jsonl").write_text(
                '[{"key":"' + key + '","trial":2}]\n[{"incomplete":'
            )
            with Devices(root) as cache:
                self.assertEqual(
                    cache.submit([(p.chart, p.nets(), SCREEN)])[0]["trial"], 2
                )

    def test_change_diagonal(self):
        sheet = certificate("pocket", next(controls()).nets())[0][0]
        a = triangles(sheet, SCREEN)
        b = triangles(sheet, Rule(32, 6, 16, flip=True))
        self.assertFalse(np.array_equal(a.triangles, b.triangles))
        self.assertAlmostEqual(faceted_area(b), 9)

    def test_gate(self):
        def obs(x):
            return {"mean": -x, "negative_magnitude": x, "min_mean_null": -2 * x}

        rows = [{"screen": obs(i), "fine": obs(i)} for i in range(32)]
        self.assertTrue(audit(rows)["pass"])
        rows[0]["screen"] = obs(100)
        self.assertFalse(audit(rows)["pass"])

    def test_scheduled_counts_and_replay(self):
        from collections import Counter

        def submit(stage, generation, proposals):
            counts[stage] += len(proposals)
            return [float((p.genes**2).sum()) for p in proposals]

        counts = Counter()
        run_campaign(submit)
        self.assertEqual(counts, {"seed": 10, "A": 4096, "B": 10000, "C": 2000})

    def test_verification_membership_and_displacements(self):
        import json
        from unittest.mock import Mock, patch

        from verify_stage import perturb, selected, verify_perturbations

        rows = [
            {
                "index": i,
                "stage": "C",
                "label": "",
                "run": SEEDS[int(i >= 6)],
                "chart": "pocket",
                "genes": p.genes.tolist(),
                "fine": {"mean": float(i)},
            }
            for i, p in enumerate(list(controls())[1:9])
        ]
        samples = selected(
            rows + [{"label": name, "stage": "seed"} for name in ("flat", "dent-03")]
        )
        self.assertEqual(len(samples), 8)
        self.assertEqual(samples[-1]["run"], SEEDS[1])
        for r in samples[:5]:
            certificate("pocket", perturb(r, -1))
            certificate("pocket", perturb(r, 1))
        devices = Mock()
        devices.submit.side_effect = lambda tasks: [
            {"mean": float(i)} for i in range(len(tasks))
        ]
        with TemporaryDirectory() as d, patch("builtins.print"):
            directory = Path(d)
            verify_perturbations(directory, devices, samples)
            stored = json.loads((directory / "verified.json").read_text())
        self.assertEqual(len(stored), 8)
        self.assertEqual(
            [len(c.args[0]) for c in devices.submit.call_args_list], [5, 5]
        )
        for key in ("minus", "plus"):
            self.assertEqual([r[key]["mean"] for r in stored[:5]], list(range(5)))
            self.assertTrue(all(key not in r for r in stored[5:]))
