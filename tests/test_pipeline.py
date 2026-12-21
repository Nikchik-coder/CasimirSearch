"""Component contracts, numerical fixtures and the portable pilot format."""

import csv
import io
import unittest
from dataclasses import replace
from functools import partial
from pathlib import Path
from unittest.mock import Mock

import numpy as np

from casimir_search.backends import CPU
from casimir_search.ellipsoids import aligned, geometry, regular
from casimir_search.interactions import subset_terms
from casimir_search.optimization import Bounds, DifferentialEvolution, Search, Sobol
from casimir_search.pilot import SixBodyFamily
from casimir_search.quadrature import ball
from casimir_search.scalar import solve_stress
from casimir_search.tables import COLS, SearchTable, load_design
from casimir_search.validation import GRIDS, HEAD, validate


class PipelineTests(unittest.TestCase):
    def test_strategy_and_score_are_independent(self):
        records = []
        progress = []

        def evaluate(point):
            return {"left": point[0], "right": -point[0]}

        def stage(search):
            point = np.array([1.0])
            search.submit(point, "start")
            point[0] = -1.0
            search.submit(point, "second")

        search = Search(evaluate, "right", records.append, progress.append)
        winner = search.run([stage])
        self.assertEqual((winner.number, search.count), (1, 2))
        self.assertEqual(winner.design[0], 1.0)
        self.assertEqual(progress, [records[0]])
        with self.assertRaises(ValueError):
            winner.design[0] = 42.0

    def test_bad_evaluation_does_not_enter_archive(self):
        records = []
        search = Search(lambda x: {"score": np.nan}, "score", records.append)
        with self.assertRaises(FloatingPointError):
            search.submit([0], "invalid")
        self.assertEqual(records, [])
        self.assertIsNone(search.best)

    def test_optimizers_accept_a_different_dimension(self):
        bounds = Bounds(np.zeros(2), np.ones(2))
        records = []

        def population(best):
            return np.vstack([best, np.random.default_rng(42).random((7, 2))])

        search = Search(lambda d: {"toy": d @ d}, "toy", records.append)
        search.run(
            [Sobol(bounds, 3, 41), DifferentialEvolution(bounds, population, 1, 41)]
        )
        self.assertEqual(search.count, 4 + 8 * 2)
        for trial in records:
            bounds.check(trial.design)

    def test_family_and_table_round_trip(self):
        stream = io.StringIO()
        family = SixBodyFamily(paired=True)
        search = Search(
            lambda d: {"minimal": -1.0, "conformal": 0.1},
            "minimal",
            SearchTable(stream),
        )
        winner = search.run([partial(family.initialize, prescan=False)])
        stream.seek(0)
        self.assertEqual(next(csv.reader(stream)), COLS)
        stream.seek(0)
        np.testing.assert_array_equal(load_design(stream), winner.design)
        with self.assertRaises(ValueError):
            family.initialize(search, start=regular(0.1))

    def test_ball_has_uniform_volume_moments(self):
        points, weights = ball(radius=0.4)
        self.assertAlmostEqual(weights.sum(), 1.0)
        np.testing.assert_allclose(weights @ points, 0, atol=1e-14)
        np.testing.assert_allclose(weights @ points**2, [0.4**2 / 5] * 3)

    def test_backend_contract(self):
        solve = Mock(wraps=CPU.solve)
        backend = replace(CPU, solve=solve)
        bodies = geometry(aligned())
        probes = np.zeros((1, 3))
        actual = solve_stress(bodies, probes, n=8, nf=4, backend=backend)
        self.assertEqual(solve.call_count, 4)
        expected = solve_stress(bodies, probes, n=8, nf=4, backend=CPU)
        np.testing.assert_allclose(actual, expected, rtol=1e-12)

    def test_subset_terms_isolate_interactions(self):
        terms = list(subset_terms(3, lambda group: np.array([group.sum() ** 2])))
        self.assertEqual([int(term[0]) for _, _, term in terms], [1, 1, 2, 1, 2, 2, 0])

    def test_archived_validation_grid(self):
        pilot = Path(__file__).resolve().parents[1] / "results/shapes_3d/pilot/verified"
        design = np.loadtxt(pilot / "spheres.csv", delimiter=",", skiprows=1)
        with (pilot / "checks.csv").open() as f:
            reference = next(csv.DictReader(f))
        result = validate("spheres", design, GRIDS[0])
        self.assertEqual(reference["design"], result.row[0])
        np.testing.assert_allclose(
            result.row[1:], [float(reference[key]) for key in HEAD[1:]], atol=1e-12
        )
        self.assertIsNone(result.volume_profile)
