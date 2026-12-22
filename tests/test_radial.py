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

    def test_equal_volumes(self):
        from casimir_search.em.targets import (
            ASPECTS,
            axes,
            certificate,
            offset,
            sample,
            support,
        )

        for target in ASPECTS:
            s = Shell(0.15, target=target)
            x, n = offset(unit(SITES), s)
            np.testing.assert_allclose((x * n).sum(1) - support(s, n), 0.35, atol=2e-12)
            a = axes(s)
            self.assertAlmostEqual(
                np.prod(a)
                * {"rod": 8, "slab": 8, "cylinder": 2 * np.pi}.get(
                    target, 4 * np.pi / 3
                ),
                0.027,
            )
            p, w = sample(s, 5)
            self.assertAlmostEqual(w.sum(), 1.0)
            np.testing.assert_allclose(w @ p, 0, atol=2e-14)
            np.testing.assert_allclose(
                w @ (p / a) ** 2,
                {
                    "cylinder": [0.25, 0.25, 1 / 3],
                    "rod": [1 / 3] * 3,
                    "slab": [1 / 3] * 3,
                }.get(target, [0.2] * 3),
            )
            body, info = build(s, 8)
            self.assertAlmostEqual(
                certificate(body[0].triangles, s)(1.0), info["clearance"]
            )
            self.assertGreaterEqual(info["clearance"], 0.35 - 1e-10)
            if target == "ball":
                self.assertAlmostEqual(
                    surface_area(s, 12), 4 * np.pi * (a[0] + 0.35) ** 2, places=7
                )

    def test_directional_basis(self):
        from casimir_search.em.sources import collocation

        for target in ("ball", "slab", "ellipsoid", "cylinder"):
            s = Shell(0.15, target=target, modes=("level", *np.linspace(-0.2, 0.3, 12)))
            p, f, y = collocation(s, 6, 0.35)
            np.testing.assert_allclose(
                f @ f.transpose(0, 2, 1), np.tile(np.eye(2), (len(p), 1, 1)), atol=1e-12
            )
            self.assertTrue(
                np.all(np.linalg.norm(y, axis=1) > np.linalg.norm(p, axis=1))
            )

    def test_operator(self):
        from casimir_search.em.envelope import Envelope
        from casimir_search.em.integrate import integrate
        from casimir_search.em.runtime import CPU

        s = Shell(0.15)
        p = np.array([[0.15, 0.0, 0.0], [0.0, -0.1, 0.0]])
        w = np.array([0.3, 0.7])
        for method in ("dual", "surface"):
            env = Envelope(w, CPU)
            if method == "dual":
                f = interior(s, p, 4, 8, 24.0, dual=True, envelope=env)
            else:
                f = integrate(
                    build(s, 4)[0], p, order=8, cutoff=24.0, batch=1, envelope=env
                )
            v = env.summary()
            self.assertAlmostEqual(v["envelope_trace"], w @ f.density)
            self.assertLessEqual(v["relaxation"], w @ f.density)
            self.assertGreater(v["relaxation"], w @ f.magnetic - 1e-8)
            self.assertLess(v["clipped"], 1e-7)

    def test_features(self):
        for f, d in (("handle", 0.0), ("overlap", 0.1)):
            for n in (12, 14, 16, 18):
                bodies, info = build(Shell(0.15, port=d, local=True, feature=f), n)
                self.assertEqual(len(bodies), 1 if f == "handle" else 3)
                self.assertLessEqual(info["faces"], 4096)
                self.assertAlmostEqual(info["clearance"], 0.35)

    def test_matching(self):
        for d in (0.0, 0.05, 0.2):
            s = Shell(0.15, port=d, refit=True, local=True)
            test = Shell(
                0.15,
                port=d,
                refit=True,
                local=True,
                modes=("zones", 0.01, 0.003, 0.001),
                matched=True,
            )
            x = build(test, 12)[1]
            self.assertAlmostEqual(build(s, 12)[1]["scale"], x["scale"])
            self.assertAlmostEqual(x["diameter"], d)

    def test_support(self):
        from casimir_search.em.radial import lift

        u = unit(SITES)
        narrow = lift(u, ("bump", 0.0025, 0, 0.035))
        wide = lift(u, ("bump", 0.0025, 0))
        self.assertAlmostEqual(narrow[0], 0.0025)
        self.assertTrue(np.all(narrow <= wide + 1e-14))
        self.assertGreater(wide.sum(), narrow.sum())
