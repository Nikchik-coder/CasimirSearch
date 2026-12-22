import unittest
from itertools import combinations

import numpy as np

from casimir_search.ym.lattice import Backend, Lattice


def dag(u):
    return u.conj().swapaxes(-1, -2)


def random_links(shape, seed=6105):
    rng = np.random.default_rng(seed)
    q = np.linalg.qr(rng.normal(size=shape) + 1j * rng.normal(size=shape))[0]
    q[..., 0, :] /= np.linalg.det(q)[..., None]
    return q


def direct(u, L):
    """Independent NumPy clover from a four-leaf signed plaquette sum."""
    links = u.reshape((L,) * 4 + (4, 3, 3))

    def loop(i, j, a, b):
        x = links[..., i, :, :] if a > 0 else dag(np.roll(links[..., i, :, :], 1, i))
        y = links[..., j, :, :] if b > 0 else dag(np.roll(links[..., j, :, :], 1, j))
        return x @ np.roll(y, -a, i) @ dag(np.roll(x, -b, j)) @ dag(y)

    p = []
    f = np.zeros((L**4, 4, 4, 3, 3), complex)
    for i, j in combinations(range(4), 2):
        p.append(np.trace(loop(i, j, 1, 1), axis1=-2, axis2=-1).real.ravel() / 3)
        v = sum(a * b * loop(i, j, a, b) for a in (-1, 1) for b in (-1, 1)).reshape(
            -1, 3, 3
        )
        w = (v - dag(v)) / 8
        w -= np.trace(w, axis1=-2, axis2=-1)[:, None, None] * np.eye(3) / 3
        f[:, i, j] = w
        f[:, j, i] = -w
    H = 2 * np.einsum("nikab,njkab->nij", f, f.conj()).real
    return np.array(p).T, np.array(
        [
            H[:, i, j]
            for i, j in [(m, m) for m in range(4)] + list(combinations(range(4), 2))
        ]
    ).T


class YangMills(unittest.TestCase):
    def test_field_layout(self):
        sim = Lattice(Backend(), 4, 5.8, 6116)
        for v in (sim.links[:-1], sim.links[::-1], sim.links.real):
            with self.assertRaises(ValueError):
                sim.observe(v)

    def test_links(self):
        sim = Lattice(Backend(), 4, 5.8, 6111)
        p, h = sim.observe(sim.links)
        np.testing.assert_array_equal(p, 1)
        np.testing.assert_array_equal(h, 0)
        sim.links = random_links(sim.links.shape)
        p, h = sim.observe(sim.links)
        x, y = direct(sim.links, 4)
        np.testing.assert_allclose(p, x, atol=2e-15)
        np.testing.assert_allclose(h, y, atol=2e-14)
        g = random_links((sim.V, 3, 3), 6106)
        trans = g[:, None] @ sim.links @ dag(g[sim.nb[:, :4]])
        for a, b in zip(sim.observe(trans), (p, h)):
            np.testing.assert_allclose(a, b, atol=1e-13)
        np.testing.assert_allclose(
            sim.loops(trans, 3, 2, 4), sim.loops(sim.links, 3, 2, 4), atol=1e-14
        )
        v = sim.smooth(sim.links, 2)
        np.testing.assert_allclose(
            g[:, None] @ v @ dag(g[sim.nb[:, :4]]), sim.smooth(trans, 2), atol=2e-13
        )
        err = lambda n: np.linalg.norm(
            sim.smooth(sim.links, n, 0.1 / n) - sim.smooth(sim.links, 16, 0.1 / 16)
        )
        self.assertGreater(err(2) / err(4), 6)
        self.assertGreater(sim.observe(v, False).mean(), p.mean())

    def test_heatbath(self):
        sim = Lattice(Backend(), 4, 0.0, 6111)
        sim.sweep(8)
        p = sim.observe(sim.links, False)
        self.assertLess(abs(p.mean()), 0.03)
        self.assertAlmostEqual(p.var(), 1 / 18, delta=0.007)
        np.testing.assert_allclose(np.linalg.det(sim.links), 1, atol=1e-13)
        hot = Lattice(Backend(), 4, 5.8, 6112, (0, 2))
        hot.sweep(6)
        np.testing.assert_array_equal(
            hot.links[hot.fixed > 0], sim.xp.tile(np.eye(3), (384, 1, 1))
        )
        self.assertGreater(hot.observe(hot.links, False).mean(), 0.4)


class Orientation(unittest.TestCase):
    def test_section(self):
        from casimir_search.ym.observations import fold

        sim = Lattice(Backend(), 4, 5.8, 6110)
        rng = np.random.default_rng(42)
        w = rng.normal(size=(4, sim.V, 3))
        h = rng.normal(size=(sim.V, 10))
        f = fold(sim, h, w, 5)
        for t in range(4):
            for j in range(3):
                z = (t + 1 + j) % 4
                axes = tuple(i for i in range(4) if i not in (t, z))
                w[t, :, j] = np.broadcast_to(
                    w[t, :, j].reshape((4,) * 4).mean(axis=axes, keepdims=True),
                    (4,) * 4,
                ).ravel()
        np.testing.assert_allclose(f[-1], fold(sim, h, w, 5)[0], atol=1e-14)
        np.testing.assert_allclose(f[:, 0], w.mean(), atol=1e-14)

    def test_square_rotation(self):
        from casimir_search.ym.observations import fold, sources

        sim = Lattice(Backend(), 4, 5.8, 6116)
        sim.sweep(2)
        _, h = sim.observe(sim.links)
        w = sources(sim, ((2, 2), (4, 2), (2, 4)), 0)
        a, b, c = [fold(sim, h, v, 3) for v in w]
        np.testing.assert_allclose(a[[0, 1, -1], 1], a[[0, 1, -1], 2], atol=2e-14)
        np.testing.assert_allclose(b[0, 1], c[0, 2], atol=2e-14)
        np.testing.assert_allclose(b[0, 2], c[0, 1], atol=2e-14)


class Matching(unittest.TestCase):
    def test_euclidean_signs(self):
        from casimir_search.ym.stress import flow_tensor, stress

        for direction in (1, 2, 3):
            # Real Minkowski E along one axis gives imaginary Euclidean F_4i.
            d = np.zeros(4)
            d[0] = d[direction] = -2
            s = stress(d, 1, 1e50)
            self.assertAlmostEqual(s[0], 1)
            self.assertAlmostEqual(s[direction], -1)
            self.assertAlmostEqual(s[direction + 3], 0)
            np.testing.assert_allclose(
                s[:4], np.diag(flow_tensor(np.diag(d), 1, 1e50)) * [-1, 1, 1, 1]
            )
            np.testing.assert_allclose(stress(d + 0.5, 1, 1.7)[4:7], s[4:7])
        x = np.array([1.0, 2.0, 3.0, 5.0])
        self.assertAlmostEqual(stress(x, 0.7, 1)[-1], -x.mean())

    def test_covariance(self):
        from casimir_search.ym.stress import jackknife, matching, spacing, wilson

        a = np.arange(1, 17, dtype=float)
        b = np.array([a, a, 2 * a, 3 * a, a, np.ones_like(a)]).T
        x, e = jackknife(b, lambda z: wilson(z, 1, 2))
        np.testing.assert_allclose(e, 0, atol=1e-14)
        self.assertAlmostEqual(x[4], 1)
        self.assertAlmostEqual(spacing(6.0), 0.09315, places=4)
        self.assertTrue(min(matching(5.8, 0.4)) > 0)
