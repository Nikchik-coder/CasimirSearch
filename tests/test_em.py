import struct
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from casimir_search.em.basis import rwg
from casimir_search.em.maps import Cube, save_map
from casimir_search.em.mesh import (
    Surface,
    check_cube_clearance,
    read_stl,
    spherical_shell,
    spline_surface,
    square,
)
from casimir_search.em.observables import (
    infinite_plates,
    minimum_null_stress,
    null_stress,
)
from casimir_search.em.solver import solve


class GeometryTests(unittest.TestCase):
    def test_control_points_and_currents(self):
        control = np.array([[[x, y, 0.0] for y in range(3)] for x in range(3)])
        control[1, 1, 2] = 4.0
        surface = spline_surface(control, 2)
        self.assertEqual(len(surface.triangles), 8)
        self.assertAlmostEqual(surface.triangles[:, :, 2].max(), 1.0)
        basis = rwg([surface])
        self.assertEqual(basis.divergence.shape, (24, 8))
        np.testing.assert_allclose(basis.divergence.sum(axis=0), 0, atol=1e-14)

    def test_grading_preserves_edges_and_checks_full_cube(self):
        plate = square(3, 0.25, 6, grading=1.6)
        x = np.unique(plate.triangles[:, :, 0].round(10))
        np.testing.assert_allclose(x[[0, -1]], [-1.5, 1.5])
        self.assertLess(x[4], 0.5)
        check_cube_clearance([plate], (0.0, 0.0, 0.0), 0.49)
        with self.assertRaisesRegex(ValueError, "target cube"):
            check_cube_clearance([plate], (0.0, 0.0, 0.0), 0.55)

    def test_stl_formats(self):
        faces = square(2, 0, 1).triangles
        with TemporaryDirectory() as folder:
            stl = Path(folder) / "geometry.stl"
            lines = ["solid example"]
            for t in faces:
                lines += ["facet normal 0 0 1", "outer loop"]
                lines += [f"vertex {x} {y} {z}" for x, y, z in t]
                lines += ["endloop", "endfacet"]
            stl.write_text("\n".join([*lines, "endsolid example"]))
            np.testing.assert_array_equal(read_stl(stl).triangles, faces)
            stl.write_bytes(
                b"solid".ljust(80)
                + struct.pack("<I", 2)
                + b"".join(struct.pack("<12fH", 0, 0, 1, *t.ravel(), 0) for t in faces)
            )
            np.testing.assert_array_equal(read_stl(stl).triangles, faces)

    def test_reject_invalid_geometry(self):
        s = square(1, 0, 2)
        with self.assertRaises(ValueError):
            Surface(np.zeros((1, 3, 3)))
        with self.assertRaisesRegex(ValueError, "surface"):
            solve([s], [[0.04, 0.02, 0]])
        with self.assertRaisesRegex(ValueError, "disjoint"):
            solve([s, s.translated([0.2, 0.3, 0])], [[0, 0, 1]])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            rwg([Surface(np.vstack([s.triangles, s.triangles]))])


class TensorTests(unittest.TestCase):
    def test_plates_and_map(self):
        cube = Cube((0.0, 0.0, 0.0), 0.5, 2)
        tensor = np.repeat(infinite_plates(1.0)[None], 8, axis=0)
        u = -(np.pi**2) / 720
        np.testing.assert_allclose(null_stress(tensor, [1, 0, 0]), 0, atol=1e-14)
        np.testing.assert_allclose(null_stress(tensor, [0, 0, 4]), 4 * u)
        np.testing.assert_allclose(minimum_null_stress(tensor), 4 * u)
        with TemporaryDirectory() as folder:
            path = Path(folder)
            summary = save_map(path, cube, tensor, [1, 0, 0])
            self.assertEqual(summary["negative_volume"], 0.125)
            self.assertEqual(summary["nec_volume"], 0.125)
            self.assertAlmostEqual(summary["energy_in_cube"], u / 8)
            self.assertAlmostEqual(summary["negative_energy"], u / 8)
            self.assertAlmostEqual(summary["mean_density"], u)
            self.assertIn("POINT_DATA 8", (path / "map.vtk").read_text())
            values = np.loadtxt(path / "map.csv", skiprows=1, delimiter=",")
            np.testing.assert_allclose(values[:, :3], cube.points)
            np.testing.assert_allclose(values[:, -16:].reshape(-1, 4, 4), tensor)

    def test_shell_refines_toward_published_center(self):
        errors = []
        for level in (0, 1):
            shell = spherical_shell(1, level)
            sol = solve([shell], [[0.0, 0.0, 0.0]], order=16, cutoff=16)
            t = sol.tensor[0]
            errors.append(abs(t[0, 0] + 0.0381))
            np.testing.assert_allclose(
                t, t[0, 0] * np.diag([1, 1 / 3, 1 / 3, 1 / 3]), atol=2e-12
            )
            np.testing.assert_allclose(sol.forces, 0)
            np.testing.assert_allclose(sol.interaction_tensor, 0, atol=1e-12)
            self.assertAlmostEqual(sol.interaction_energy, 0.0)
        self.assertLess(errors[1], errors[0])
        self.assertLess(errors[1], 0.008)

    def test_off_axis_force_is_energy_derivative(self):
        bottom = square(2, -0.5, 2)
        top = square(2, 0.5, 2).translated([0.4, 0.15, 0])

        def measure(delta):
            return solve(
                [bottom, top.translated(delta)], [[0.0, 0.0, 0.0]], order=12, cutoff=16
            )

        sol = measure(np.zeros(3))
        self.assertLess(sol.interaction_energy, 0.0)
        self.assertLess(sol.forces[1, 2], 0.0)
        np.testing.assert_allclose(sol.forces.sum(axis=0), 0, atol=1e-14)
        for axis in np.eye(3):
            step = axis * 1e-4
            force = (
                measure(-step).interaction_energy - measure(step).interaction_energy
            ) / 2e-4
            np.testing.assert_allclose(
                sol.forces[1] @ axis, force, rtol=1e-5, atol=1e-8
            )

    def test_covariance_under_scaling_rotation_and_translation(self):
        scene = [square(2, z, 2) for z in (-0.5, 0.5)]
        p = np.array([[0.2, 0.1, 0.05]])
        rotation = np.eye(3)[[1, 2, 0]]
        transform = np.eye(4)
        transform[1:, 1:] = rotation

        def move(x):
            return 2 * x @ rotation.T + [0.3, 1, 2]

        a = solve(scene, p, order=12, cutoff=20)
        b = solve(
            [Surface(move(s.triangles)) for s in scene], move(p), order=12, cutoff=10
        )
        np.testing.assert_allclose(b.forces * 4, a.forces @ rotation.T, atol=1e-10)
        np.testing.assert_allclose(
            b.tensor * 16, transform @ a.tensor @ transform.T, atol=1e-10
        )
        self.assertAlmostEqual(a.interaction_energy, 2 * b.interaction_energy)
        t = a.tensor[0]
        self.assertAlmostEqual(t[0, 0], np.trace(t[1:, 1:]))
        self.assertLess(a.interaction_tensor[0, 0, 0], 0.0)
