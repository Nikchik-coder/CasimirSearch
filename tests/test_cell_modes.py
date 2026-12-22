import unittest

import numpy as np

from casimir_search.em.cell_modes import means, spectrum, thermal
from casimir_search.em.chamber import at, field


class TransmissionTest(unittest.TestCase):
    def test_sphere(self):
        nm = 500
        radii = np.array([30, 65])
        s = spectrum(lambda p: 0.5 * np.ones(len(p)), nm, 40, 5, 8, 18, 42.0)
        a = means(nm, radii, s)
        b = 3 * at(field(nm, 40, 300, 22, 55)[3], radii * 2 / nm)
        np.testing.assert_allclose(a, b, rtol=0.0005)

    def test_moments(self):
        x, w, h = thermal(366, 300, 42, 18)
        z = np.arange(h, 42, h)
        for i in [0, 1, 2, 10]:
            self.assertAlmostEqual((w @ x**i) / ((z**i).sum() * h), 1.0)

    def test_cells(self):
        from casimir_search.em.device_geometry import geometry
        from casimir_search.em.mesh import spherical_shell

        p = spherical_shell(1, 2).triangles.reshape(-1, 3)
        for name in [
            "wp0",
            "wp2",
            "sphere",
            "cube",
            "rhombic-dodecahedron",
            "truncated-octahedron",
            "hex-prism",
        ]:
            f, V = geometry(name, (0,))
            self.assertGreater(V, 0.5)
            self.assertTrue(np.all((f(p) > 0.42) & (f(p) < 0.98)), name)

    def test_radius(self):
        from casimir_search.em.cell_modes import directions
        from casimir_search.em.device_geometry import geometry

        p = directions(5, 18)[0]
        for name in (
            "cube",
            "hex-prism",
            "rhombic-dodecahedron",
            "truncated-octahedron",
        ):
            for power in (0, 4, 8):
                r = geometry(name, (power,))[0](p)
                self.assertGreater(r.min(), 0.36, (name, power, r.min()))
