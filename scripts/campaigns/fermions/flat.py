"""Infinite-space polarization of three-dimensionally structured fields."""

import argparse
from itertools import product
from pathlib import Path

from pilot import save

from casimir_search.fermions.flat import SHAPES, response

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    records = []
    for shape, width, box, n in product(SHAPES, [1, 10, 100], [12, 16], [16, 24]):
        records.append(
            {
                "shape": shape,
                "width_compton": width,
                "period_widths": box,
                "cutoff": n,
                "rms_T": 1.0,
                **response(shape, n, width, 1.0, box),
            }
        )
    save(out / "flat.csv", records)
