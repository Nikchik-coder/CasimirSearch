import unittest

import numpy as np

from casimir_search.em.bloch import axial, coupled, crystal, neighbors, rotations


class LatticeTests(unittest.TestCase):
    def test_translation(self):
        for L in (1, 3, 5):
            mat = axial(L, 22, 1.3, np.array([0.45, 3.0, 9.0]), 0.6)
            # Reverse axial displacement by a pi rotation around y.
            Q = rotations(L, ((0.0, 0.0, -1.0),))[0]
            Q = np.kron(np.eye(2), Q)
            np.testing.assert_allclose(Q @ Q.T, np.eye(len(Q)), atol=2e-12)
            np.testing.assert_allclose(mat.transpose(0, 2, 1), Q @ mat @ Q.T, atol=1e-8)

    def test_bloch(self):
        for name, n in zip(("SC", "BCC", "FCC", "HCP"), (6, 8, 12, 12), strict=True):
            self.assertEqual(
                sum(len(d) for i, j, x, d in neighbors(name, 1)),
                n * len(crystal(name)[1]),
            )
        delta, _ = coupled("FCC", 400, 40, 150, 50, 2, 12, 1.0, 3, 1.3)
        self.assertTrue((delta[:, 0] < 0).all() and (delta[:, 1] > 0).all())

    def test_scattering(self):
        from casimir_search.em.cell_array import array_shift

        res = array_shift(400, 40, 150, 0, 0, 3, 2, 3, 1.0, 1.3)
        delta, _ = coupled("FCC", 400, 40, 150, 50, 2, 14, 1.0, 3, 1.3)
        np.testing.assert_allclose(
            delta.sum(1), [res["pair"], res["change"]], rtol=1e-9
        )

    def test_connected_host(self):
        from casimir_search.em.shared import void_ports, web_shift

        z = np.array([0.3, 1.0, 2.0])
        km, T, W = void_ports(3, 400, 150, z, z * 0 + 1, material=None)
        np.testing.assert_array_equal(km, z)
        np.testing.assert_allclose(T, 0.0, atol=1e-13)
        self.assertTrue(np.all(W[:, :15] > 0))
        v = web_shift(400, 150, 50, 2, 3, 1.01, 9, 6)
        self.assertGreater(v["TE"], 0)
        self.assertLess(v["TM"], 0)
