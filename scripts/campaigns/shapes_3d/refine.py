"""Additional rotated meshes with shallower interior sources for the flat ellipsoid."""

import csv
from pathlib import Path

import numpy as np

from casimir_search.tables import write_validation
from casimir_search.validation import HEAD, validate

if __name__ == "__main__":
    dest = Path("refined")
    dest.mkdir(exist_ok=False)
    with (dest / "checks.csv").open("x", newline="", buffering=1) as f:
        writer = csv.writer(f)
        writer.writerow(HEAD)
        for n, eta, rot in [
            (96, 0.68, 0),
            (144, 0.68, 1),
            (176, 0.68, 2),
            (224, 0.68, 0),
            (256, 0.68, 1),
        ]:
            for label in ["spheres", "ellipsoids"] if n == 256 else ["ellipsoids"]:
                d = np.loadtxt("verified/" + label + ".csv", delimiter=",", skiprows=1)
                result = validate(
                    label,
                    d,
                    (n, eta, rot, 30, 18.0, 3, 12, 7, 72),
                    profile=n == 256,
                )
                write_validation(writer, dest, result)
                print(label, n, np.array(result.row[10:]), flush=True)
