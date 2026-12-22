import unittest

import numpy as np

from casimir_search.em.radial import (
    ORBIT,
    SITES,
    position_normal,
    power_radius,
    surface,
    surface_area,
    unit,
)
from casimir_search.em.shell import Shell, build
from casimir_search.em.sources import interior


class RadialTests(unittest.TestCase):
    def test_nodes(self):
        self.assertEqual(len(SITES), 98)
        self.assertEqual(len(set(ORBIT)), 6)
        for tag in [
            ("bump", 0.005, 0),
            ("pit", 0.01, 2),
            ("wave", 0.02, 6),
            ("zones", 0.02, 0.01, 0),
            ("spline", *np.linspace(-1, 1, 125)),
            ("level", *np.linspace(-0.4, 0.4, 12)),
            ("power", 6),
        ]:
            s = Shell(0.15, modes=tag)
            p, n = position_normal(SITES, s)
            self.assertTrue(np.all((n * p).sum(1) > 0))
            self.assertGreaterEqual(
                np.linalg.norm(np.maximum(abs(p) - 0.15, 0), axis=1).min(), 0.35 - 1e-10
            )
            self.assertGreaterEqual(build(s, 8)[1]["clearance"], 0.35 - 1e-9)
        np.testing.assert_allclose(
            surface(SITES, Shell(0.15, modes=("bump", 0.005, 0)))[0],
            surface(SITES, Shell(0.15))[0] + 0.005 * unit(SITES[0]),
        )
        self.assertAlmostEqual(surface_area(Shell(0.15), 16), 4.058584, delta=0.003)

    def test_super(self):
        v = 0.15 + 0.35 * abs(unit(np.random.default_rng(42).normal(size=(5000, 3))))
        for p in (3, 4, 6, 8, 12, 32):
            self.assertLessEqual(
                np.linalg.norm(v, ord=p, axis=1).max(), power_radius(p, 0.3)
            )

    def test_spectral(self):
        spec = []
        f = interior(
            Shell(0.15, modes=("bump", 0.01, 0)),
            np.zeros((1, 3)),
            4,
            8,
            24,
            dual=True,
            spectrum=spec,
        )
        self.assertEqual(len(spec), 8)
        np.testing.assert_allclose(
            np.sum([e + m for _, _, e, m in spec], axis=0), f.density
        )

    def test_move_ports_and_seams(self):
        for s in (
            Shell(
                0.15,
                port=0.2,
                local=True,
                refit=True,
                modes=("zones", 0.03, 0.01, 0.02),
            ),
            Shell(
                0.15,
                gap=0.02,
                refit=True,
                modes=("spline", *np.linspace(-0.9, 0.9, 125)),
            ),
        ):
            bodies, info = build(s, 8)
            self.assertAlmostEqual(
                info["gap"] + info["diameter"], s.gap + s.port, places=8
            )
            if s.gap:
                x, y = [bodies[i].triangles.reshape(-1, 3) for i in (0, 2)]
                self.assertAlmostEqual(
                    np.linalg.norm(x[:, None] - y[None], axis=-1).min(), 0.02, places=8
                )
