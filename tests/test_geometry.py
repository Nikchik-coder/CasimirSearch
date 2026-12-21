import json
import math
import unittest
from pathlib import Path

from casimir_search.geometry import staggered_triples

CONFIG = (
    Path(__file__).resolve().parents[1]
    / "scripts/campaigns/shapes_3d/configs/staggered.json"
)


class GeometryTests(unittest.TestCase):
    def setUp(self):
        self.seed = json.loads(CONFIG.read_text(encoding="utf-8"))

    def test_seed_and_control_share_volume_and_clearance(self):
        for ratio in [self.seed["aspect_ratio"], 1.0, 0.8]:
            with self.subTest(ratio=ratio):
                bodies = staggered_triples(**dict(self.seed, aspect_ratio=ratio))
                self.assertEqual(len(bodies), 6)
                for body in bodies:
                    a, b = body.polar_radius, body.equatorial_radius
                    self.assertAlmostEqual(a / b, ratio)
                    self.assertAlmostEqual(a * b**2, self.seed["sphere_radius"] ** 3)
                    self.assertAlmostEqual(math.hypot(*body.axis), 1.0)
                    # Projection of the spheroid onto the transverse plane.
                    x, y, _ = body.center
                    nx, ny, nz = body.axis
                    self.assertAlmostEqual(x * ny - y * nx, 0.0)
                    width = math.sqrt(a**2 * (1 - nz**2) + b**2 * nz**2)
                    self.assertAlmostEqual(
                        math.hypot(x, y) - width, self.seed["tube_radius"]
                    )

    def test_stagger_and_separation(self):
        bodies = staggered_triples(**self.seed)
        for i, body in enumerate(bodies):
            x, y, z = body.center
            sign = -1 if i < 3 else 1
            self.assertAlmostEqual(z, sign * self.seed["layer_separation"] / 2)
            self.assertAlmostEqual(
                body.axis[2], sign * math.cos(math.radians(self.seed["tilt_deg"]))
            )
            angle = 120 * (i % 3) + (self.seed["twist_deg"] if i >= 3 else 0)
            self.assertAlmostEqual(
                math.cos(math.atan2(y, x) - math.radians(angle)), 1.0
            )

    def test_invalid_inputs(self):
        for change in [
            {"twist_deg": True},
            {"aspect_ratio": 0.0},
            {"sphere_radius": -1.0},
            {"tube_radius": 0.0},
            {"tilt_deg": math.nan},
            {"layer_separation": math.inf},
            {"twist_deg": 0.0, "layer_separation": 0.1},
        ]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                staggered_triples(**(self.seed | change))
