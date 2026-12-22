"""Interior image values for a welded unit cube, independent of surface currents."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

from pack_topology import table

from casimir_search.em.cavity import image_density
from casimir_search.em.maps import Cube
from casimir_search.em.metrics import measure


def box(task):
    count, order = task
    points = Cube((0, 0, 0), 0.3, count).points
    values = image_density(points, order=order, terms=10)
    result = measure(values, 0.3**3)
    return {
        "grid": count,
        "order": order,
        "terms": 10,
        "mean": result.mean,
        "negative_magnitude": -result.negative_energy,
        "sd": float(values.std()),
        "low": float(values.min()),
        "high": float(values.max()),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    with ProcessPoolExecutor(4) as pool:
        table(args.out, list(pool.map(box, product((6, 10, 14, 20, 30), (32, 48)))))
