import sys
import unittest
from pathlib import Path

import numpy as np

from casimir_search.em.enclosure import Case, audit, channel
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
