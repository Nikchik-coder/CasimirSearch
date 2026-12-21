import unittest

import numpy as np

from casimir_search.bdm import direct_linear_flux, linear_flux
from casimir_search.em.basis import rwg
from casimir_search.em.mesh import Surface, square
from casimir_search.em.panels import PanelRule
from casimir_search.em.runtime import CPU


class FluxTests(unittest.TestCase):
    def test_subspace_and_global_charge(self):
        pair = [square(3, -0.5, 4), square(2.9, 0.5, 4)]
        low, high = rwg(pair), linear_flux(pair)
        for a, b in zip(
            (*low.components, low.divergence),
            (*high.components, high.divergence),
            strict=True,
        ):
            np.testing.assert_allclose(
                a.toarray(), (b[:, ::2] + b[:, 1::2]).toarray(), atol=1e-14
            )
        np.testing.assert_allclose(high.divergence.sum(axis=0), 0.0, atol=1e-14)

    def test_independent_reordering(self):
        bodies = [square(2.0, -0.5, 3), square(2.0, 0.5, 3)]
        points = np.array([[0.0, 0.0, 0.0], [0.05, -0.03, 0.12]])

        def run(pair):
            return direct_linear_flux(
                pair,
                points,
                runtime=CPU,
                order=8,
                cutoff=20,
                panels=PanelRule(8, near=1.5),
            )

        ref = run(bodies)
        # Reorder the faces and thus edge labels but preserve quadrature orientation.
        alt = run([Surface(b.triangles[::-1]) for b in bodies[::-1]])
        np.testing.assert_allclose(alt, ref, atol=1e-11)
        np.testing.assert_allclose(
            ref[:, 0, 0], np.trace(ref[:, 1:, 1:], axis1=1, axis2=2), atol=1e-13
        )
