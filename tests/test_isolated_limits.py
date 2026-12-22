"""Check the large single-body validation limit before expensive assembly."""

import unittest
from unittest.mock import patch

from casimir_search.em.integrate import integrate
from casimir_search.em.mesh import square


class IsolatedLimitTests(unittest.TestCase):
    def test_isolated_limit_matches_fine_mesh_only(self):
        points = [[0.0, 0.0, 0.0]]
        with patch(
            "casimir_search.em.integrate.rwg", side_effect=RuntimeError("assembly")
        ):
            with self.assertRaisesRegex(RuntimeError, "assembly"):
                integrate([square(3.0, 0.5, 46)], points)
            with self.assertRaisesRegex(ValueError, "4232"):
                integrate([square(3.0, 0.5, 47)], points)
            with self.assertRaisesRegex(ValueError, "4096"):
                integrate([square(3.0, 0.5, 33), square(3.0, -0.5, 33)], points)
