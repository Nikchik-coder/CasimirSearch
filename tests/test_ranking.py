import unittest

import numpy as np

from casimir_search.em.ranking import compare_ranks, scores


class RankingTests(unittest.TestCase):
    def test_select_one_null_direction_for_entire_region(self):
        field = np.array([np.diag([-2.0, -4, 1, 1]), np.diag([1.0, 1, -2, 2])])
        values = scores(field, 0.2)
        self.assertEqual(values["negative_magnitude"], 0.2)
        self.assertEqual(values["mean"], -0.5)
        self.assertEqual(values["min_mean_null"], -2.0)
        self.assertEqual(values["axial_mean_null"], 1.0)
        self.assertEqual(values["local_min_null"], -6.0)
        with self.assertRaises(ValueError):
            scores(field * np.nan, 1)

    def test_ambiguous_cutoff_and_missed_leaders_fail(self):
        a = np.arange(20)
        self.assertTrue(compare_ranks(a, a**2)["rank_pass"])
        b = a.copy()
        b[4:6] = 4
        self.assertFalse(compare_ranks(b, b)["rank_pass"])
        b[4:6] = [5, 4]
        self.assertFalse(compare_ranks(a, b)["rank_pass"])
        self.assertFalse(compare_ranks(a, np.zeros_like(a))["rank_pass"])
