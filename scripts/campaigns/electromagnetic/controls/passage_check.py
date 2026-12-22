"""Paired grid, radial oxide, nonlocal-layer and fabrication controls."""

import json
import sys
from pathlib import Path

import numpy as np
from passage_scan import campaign

from casimir_search.em.passage import SI, Section, solve


def trials(names):
    for name in names:
        for q in (1, 2, 3):
            yield name, 80, q
        for o in range(1, 6):
            yield name, 80, 2, 1, 0, "Al", o
        for s in (-2, 2, "hydro"):
            yield name, 80, 2, 1, 0, "Al", 0, s
        for T in (4, 77, 300):
            yield name, 80, 2, 1, T
        for m in ("Ag", "Au", "PEC"):
            yield name, 80, 2, 1, 0, m
    for d in (120, 210):
        yield "sphere", d, 3
    for name in names:
        for count in (2, 4, 8, 16, 32, 64):
            yield name, 80, 1, count


def controls():
    for n in (48, 80, 112):
        p = ([200, 100, 100, 200], [0, 800, 800, 0], [800] * 4)
        print(
            "plate",
            n,
            solve(Section(np.linspace(0, 800, n + 1), 1), p, 26, 10, metal="PEC")[0][
                2, 0, 0
            ],
            "exact",
            -(np.pi**2) * SI / (180 * 16),
        )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    controls()
    names = json.loads((root.parent / "passage-de-01" / "names.json").read_text())
    campaign(root, trials(names))
