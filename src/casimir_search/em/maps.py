"""Sample a cubic target and export solver-independent static tensor maps."""

from dataclasses import dataclass

import numpy as np

from .observables import minimum_null_stress, null_stress


@dataclass(frozen=True)
class Cube:
    center: tuple[float, float, float]
    extent: float
    count: int

    def __post_init__(self):
        if (
            not 1 <= self.count <= 40
            or not np.isfinite(self.extent)
            or self.extent <= 0
        ):
            raise ValueError(
                "Expected a positive cube width and 1 to 40 cells on each axis"
            )
        if np.shape(self.center) != (3,) or not np.all(np.isfinite(self.center)):
            raise ValueError("Expected a finite 3D center")

    @property
    def step(self):
        return self.extent / self.count

    @property
    def points(self):
        # Cell midpoints in VTK order, x varying fastest.
        s = (np.arange(self.count) - (self.count - 1) / 2) * self.step
        z, y, x = np.meshgrid(s, s, s, indexing="ij")
        return np.stack((x, y, z), axis=-1).reshape(-1, 3) + self.center


def fields(tensor, direction):
    density = tensor[:, 0, 0]
    q = null_stress(tensor, direction)
    lowest = minimum_null_stress(tensor)
    return {
        "density": density,
        "null_stress": q,
        "min_null": lowest,
        "negative_density": (density < 0).astype(int),
        "nec_violation": (lowest < 0).astype(int),
    }


def save_map(folder, cube, tensor, direction):
    """Write all sampled values. Sign flags have no uncertainty margin."""
    points = cube.points
    data = fields(tensor, direction)
    if tensor.shape != (len(points), 4, 4) or not np.isfinite(tensor).all():
        raise ValueError("Expected a finite 4 by 4 tensor per point")
    columns = [f"T{i}{j}" for i in range(4) for j in range(4)]
    header = ",".join(["x", "y", "z", *data, *columns])
    np.savetxt(
        folder / "map.csv",
        np.column_stack([points, *data.values(), tensor.reshape(-1, 16)]),
        delimiter=",",
        header=header,
        comments="",
        fmt="%.16g",
    )
    with (folder / "map.vtk").open("x") as stream:
        n = cube.count
        print(
            "# vtk DataFile Version 3.0",
            "PEC vacuum cell centers",
            "ASCII",
            "DATASET STRUCTURED_POINTS",
            f"DIMENSIONS {n} {n} {n}",
            "ORIGIN " + " ".join(map(str, points[0])),
            "SPACING " + " ".join([str(cube.step)] * 3),
            f"POINT_DATA {len(points)}",
            sep="\n",
            file=stream,
        )
        for key, values in data.items():
            print(f"SCALARS {key} double 1\nLOOKUP_TABLE default", file=stream)
            np.savetxt(stream, values)
        print("TENSORS spatial_stress double", file=stream)
        np.savetxt(stream, tensor[:, 1:, 1:].reshape(-1, 3))
    return {
        "energy_in_cube": float(data["density"].sum() * cube.step**3),
        "negative_energy": float(np.minimum(data["density"], 0).sum() * cube.step**3),
        "mean_density": float(data["density"].mean()),
        "negative_volume": float(data["negative_density"].sum() * cube.step**3),
        "nec_volume": float(data["nec_violation"].sum() * cube.step**3),
    }
