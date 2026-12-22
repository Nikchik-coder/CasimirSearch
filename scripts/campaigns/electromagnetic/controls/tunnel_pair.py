"""Paired volume reruns of finite optimized curves, thermal and oxide controls."""

import json
import sys
from pathlib import Path

from tunnel_grid import campaign

from casimir_search.em.tunnels import SCALES


def cases(base):
    src = base / "tunnel-refine-01"
    al = json.loads((src / "Al.json").read_text())
    pec = json.loads((src / "PEC.json").read_text())
    long = json.loads((base / "tunnel-search-01" / "names.json").read_text())
    for name, k in al + pec + long:
        for q in (1, 2, 3):
            yield name, k, q, "PEC" if [name, k] in pec else "Al"
    for q in (1, 2, 3):
        yield "40_193_160_109_151_142_119", 4.3, q
    for name, k in [al[0], long[1], pec[0]]:
        for T in (0, 4, 77, 300):
            for o in (0, 1, 3, 5):
                yield name, k, 2, "Al", T, o
        for scale in SCALES:
            yield name, scale, 1, "Al"
    for k in SCALES:
        for name in ("flare", "cosine"):
            yield name, k, 1, "PEC"


if __name__ == "__main__":
    root = Path(sys.argv[1])
    campaign(root, cases(root.parent))
