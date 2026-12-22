import unittest

import numpy as np
from scipy.optimize import minimize

from casimir_search.em.rounded_family import area
from casimir_search.em.shell import Shell, build, clearance, topology


class ShellTests(unittest.TestCase):
    def test_weld_and_target(self):
        for k in (0, 0.15, 0.3, 0.5):
            (body,), info = build(Shell(k), 6)
            self.assertEqual(topology(body.triangles), (1, 0, 2))
            self.assertAlmostEqual(info["clearance"], 0.35, places=9)
            self.assertAlmostEqual(info["area"] / area(k), 1, delta=0.065)
        self.assertAlmostEqual(info["area"], 6.0)

    def test_distance(self):
        rng = np.random.default_rng(42)
        for _ in range(15):
            tri = rng.normal(size=(3, 3)) * 0.22
            tri[:, 0] = rng.uniform(0.4, 0.6, 3)

            def objective(w, tri=tri):
                return np.sum(np.maximum(abs(w @ tri) - 0.15, 0) ** 2)

            result = minimize(
                objective,
                np.ones(3) / 3,
                method="SLSQP",
                bounds=[(0, 1)] * 3,
                constraints={"type": "eq", "fun": lambda w: w.sum() - 1},
                tol=1e-13,
            )
            self.assertAlmostEqual(
                clearance(tri[None], 0.15), np.sqrt(result.fun), places=7
            )

    def test_seam(self):
        bodies, info = build(Shell(0.15, gap=0.02), 8)
        self.assertEqual(len(bodies), 6)
        for a, b in [(0, 2), (3, 4), (1, 5)]:
            v, w = [bodies[i].triangles.reshape(-1, 3) for i in [a, b]]
            self.assertAlmostEqual(
                np.linalg.norm(v[:, None] - w, axis=-1).min(), info["gap"], places=9
            )

    def test_ports(self):
        for k in (0.0, 0.15, 0.5):
            (body,), info = build(Shell(k, port=0.1), 8)
            self.assertEqual(topology(body.triangles), (1, 64, 0))
            tri = body.triangles[:, :, :2]
            delta = np.roll(tri, 1, axis=1) - tri
            f = np.clip(
                -(tri * delta).sum(2) / np.maximum((delta**2).sum(2), 1e-20), 0, 1
            )
            self.assertAlmostEqual(
                2 * np.linalg.norm(tri + f[:, :, None] * delta, axis=2).min(),
                info["diameter"],
                places=9,
            )

    def test_external_dipoles(self):
        from casimir_search.em.sources import interior, traces

        a = np.array([[0.2, 0.1, 0.4]])
        b = np.array([[-0.1, 0.5, 0]])
        for t in (False, True):
            x = traces(a, b, 1.3, np, curl=t)
            np.testing.assert_allclose(x, traces(b, a, 1.3, np, curl=t).swapaxes(2, 3))
        for t in (False, True):
            f = interior(Shell(0.0), np.zeros((1, 3)), 4, 12, 25.0, depth=0.65, dual=t)
            u = f.tensor[0, 0, 0]
            if t:
                self.assertAlmostEqual(u, -0.275576435, delta=0.003)
            np.testing.assert_allclose(
                f.tensor[0, 1:, 1:], np.eye(3) * u / 3, atol=1.0e-10
            )

    def test_refit(self):
        for s in (
            Shell(0.15, port=0.05, refit=True),
            Shell(0.0, gap=0.10, refit=True),
            Shell(0.15, gap=0.02, refit=True),
        ):
            _, info = build(s, 8)
            self.assertAlmostEqual(
                info["diameter"] + info["gap"], s.gap + s.port, places=8
            )
            self.assertAlmostEqual(info["clearance"], 0.35, places=9)

    def test_local_bore(self):
        for size in (8, 12, 16, 18):
            bodies, info = build(Shell(0.15, port=0.20, local=True, refit=True), size)
            self.assertLessEqual(info["faces"], 4096)
            self.assertAlmostEqual(info["diameter"], 0.2, places=8)
            self.assertEqual(topology(bodies[0].triangles)[2], 0)
